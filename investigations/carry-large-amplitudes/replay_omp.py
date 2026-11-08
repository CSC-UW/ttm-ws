"""Replays the carry's circus-omp matching of one tetrode in the 1 s chunk that holds a given fit, with the
carry's whitened recording, its bank for the window (bankin_wNN.npz), its amplitude bounds and the node
pipeline's margin, and keeps every atom the matcher selected, not only those inside the bounds.

omp_trace is SpikeInterface 0.105.4's CircusOMPPeeler.compute_matching (numpy engine) with additions: each
selection's order and pass, the pivot (Lkk) its Cholesky row got and the size of the set it was solved with,
and, for the given fit's atom (template and sample), its amplitude after every solve that included it, one
value per copy of the atom in the solved set, and the whole solved set of the first solve that put it over 100.
It is also run with skip_duplicates, a candidate fix: an atom the matcher has already selected is not
selected again, and its scalar product is set to -inf; the valid fits of the two runs are compared. The matcher can select an atom more than once; all copies
write to the same cell of its amplitude grid, the last write kept.
The stock matcher is run on the same traces, and both are compared with the fits the carry stored.

Arguments: output CSV, then one or more cases experiment:window:frame:unit."""
import json
import sys

import numpy as np
import pandas as pd
from scipy import ndimage
from scipy.linalg import get_blas_funcs, get_lapack_funcs, solve_triangular
from spikeinterface.core import get_chunk_with_margin
from spikeinterface.sortingcomponents.matching.method_list import matching_methods

from ttm import carry as cr
from ttm.matching import group_templates

TD = "/nvme/neuropixels/tetrode_data"
S = {"TTM-003-48H": "2026-10-20_09-02-12", "TTM-003-48H-2": "2026-11-03_09-01-38"}
CHUNK = 30000


def omp_trace(self, traces, watch, skip_duplicates=False):
    (potrs,) = get_lapack_funcs(("potrs",), dtype=np.float32)
    (nrm2,) = get_blas_funcs(("nrm2",), dtype=np.float32)
    omp_tol = np.finfo(np.float32).eps
    neighbor_window = self.num_samples - 1
    min_amplitude, max_amplitude = self.amplitudes[:, 0][:, np.newaxis], self.amplitudes[:, 1][:, np.newaxis]
    num_timesteps = traces.shape[0]
    num_peaks = num_timesteps - neighbor_window
    scalar_products = np.zeros((self.num_templates, num_peaks), dtype=np.float32)
    spatially_filtered_data = np.matmul(self.spatial, traces.T[np.newaxis, :, :])
    scaled_filtered_data = spatially_filtered_data * self.singular
    from scipy.signal import oaconvolve
    objective_by_rank = oaconvolve(scaled_filtered_data, self.temporal, axes=2, mode="valid")
    scalar_products += np.sum(objective_by_rank, axis=0)
    num_peaks = scalar_products.shape[1]
    assert len(self.ignore_inds) == 0 and self.stop_criteria == "max_failures" and self.vicinity > 0
    M = np.zeros((self.num_templates, self.num_templates), dtype=np.float32)
    all_selections = np.empty((2, scalar_products.size), dtype=np.int32)
    final_amplitudes = np.zeros(scalar_products.shape, dtype=np.float32)
    num_selection = 0
    full_sps = scalar_products.copy()
    all_amplitudes = np.zeros(0, dtype=np.float32)
    is_in_vicinity = np.zeros(0, dtype=np.int32)
    num_valids = 0
    nb_failures = self.max_failures
    pivots, set_sizes, passes, history = [], [], [], []
    blowup = None
    chosen = set()
    n_pass = 0
    do_loop = True
    while do_loop:
        best_cluster_inds = np.argmax(scalar_products, axis=0, keepdims=True)
        products = np.take_along_axis(scalar_products, best_cluster_inds, axis=0)
        result = ndimage.maximum_filter(products[0], size=self.vicinity, mode="constant", cval=0)
        cond_1 = products[0] / self.norms[best_cluster_inds[0]] > 0.25
        cond_2 = np.abs(products[0] - result) < 1e-9
        peak_indices = np.flatnonzero(cond_1 * cond_2)
        if len(peak_indices) == 0:
            break
        for peak_index in peak_indices:
            best_cluster_ind = best_cluster_inds[0, peak_index]
            if skip_duplicates and (int(best_cluster_ind), int(peak_index)) in chosen:
                scalar_products[best_cluster_ind, peak_index] = -np.inf
                continue
            pivot = 1.0
            if num_selection > 0:
                delta_t = selection[1] - peak_index
                idx = np.flatnonzero((delta_t < self.num_samples) & (delta_t > -self.num_samples))
                myline = neighbor_window + delta_t[idx]
                myindices = selection[0, idx]
                n_overlaps = len(self.unit_overlaps_indices[best_cluster_ind])
                local_overlaps = self.overlaps[best_cluster_ind, :n_overlaps]
                overlapping_templates = self.unit_overlaps_indices[best_cluster_ind]
                table = self.unit_overlaps_tables[best_cluster_ind]
                if num_selection == M.shape[0]:
                    Z = np.zeros((2 * num_selection, 2 * num_selection), dtype=np.float32)
                    Z[:num_selection, :num_selection] = M
                    M = Z
                mask = np.isin(myindices, overlapping_templates)
                a, b = myindices[mask], myline[mask]
                M[num_selection, idx[mask]] = local_overlaps[table[a], b]
                is_in_vicinity = np.flatnonzero(np.abs(delta_t) < self.vicinity)
                if len(is_in_vicinity) > 0:
                    L = M[is_in_vicinity, :][:, is_in_vicinity]
                    M[num_selection, is_in_vicinity] = solve_triangular(
                        L, M[num_selection, is_in_vicinity], trans=0, lower=1, overwrite_b=True, check_finite=False)
                    v = nrm2(M[num_selection, is_in_vicinity]) ** 2
                    Lkk = 1 - v
                    if Lkk <= omp_tol:
                        break
                    M[num_selection, num_selection] = np.sqrt(Lkk)
                    pivot = float(Lkk)
                else:
                    M[num_selection, num_selection] = 1.0
            else:
                M[0, 0] = 1
            all_selections[:, num_selection] = [best_cluster_ind, peak_index]
            chosen.add((int(best_cluster_ind), int(peak_index)))
            num_selection += 1
            pivots.append(pivot)
            passes.append(n_pass)
            selection = all_selections[:, :num_selection]
            res_sps = full_sps[selection[0], selection[1]]
            is_in_vicinity = np.append(is_in_vicinity, num_selection - 1)
            all_amplitudes = np.append(all_amplitudes, np.float32(1))
            set_sizes.append(int(is_in_vicinity.size))
            L = M[is_in_vicinity, :][:, is_in_vicinity]
            new_amplitudes, _ = potrs(L, res_sps[is_in_vicinity], lower=True, overwrite_b=False)
            sub_selection = selection[:, is_in_vicinity]
            new_amplitudes /= self.norms[sub_selection[0]]
            hit = np.flatnonzero((sub_selection[0] == watch[0]) & (sub_selection[1] == watch[1]))
            if hit.size:
                history.append({"order": num_selection - 1, "pass": n_pass, "set_size": int(sub_selection.shape[1]),
                                "copies": int(hit.size), "amplitudes": new_amplitudes[hit].tolist(),
                                "stored": float(new_amplitudes[hit[-1]])})
                if abs(new_amplitudes[hit[-1]]) > 100 and blowup is None:
                    blowup = pd.DataFrame({"template": sub_selection[0], "sample_index": sub_selection[1].astype(np.int64)
                                           + self.nbefore, "amplitude": new_amplitudes,
                                           "pivot": np.asarray(pivots)[is_in_vicinity],
                                           "order": is_in_vicinity, "solve_order": num_selection - 1})
            diff_amplitudes = new_amplitudes - final_amplitudes[sub_selection[0], sub_selection[1]]
            modified = np.flatnonzero(np.abs(diff_amplitudes) > omp_tol)
            final_amplitudes[sub_selection[0], sub_selection[1]] = new_amplitudes
            for i in modified:
                tmp_best, tmp_peak = sub_selection[:, i]
                diff_amp = diff_amplitudes[i] * self.norms[tmp_best]
                n_overlaps = len(self.unit_overlaps_indices[tmp_best])
                local_overlaps = self.overlaps[tmp_best, :n_overlaps]
                overlapping_templates = self.units_overlaps[tmp_best]
                tmp = tmp_peak - neighbor_window
                idx = [max(0, tmp), min(num_peaks, tmp_peak + self.num_samples)]
                tdx = [idx[0] - tmp, idx[1] - tmp]
                to_add = diff_amp * local_overlaps[:, tdx[0]:tdx[1]]
                scalar_products[overlapping_templates, idx[0]:idx[1]] -= to_add
        is_valid = (final_amplitudes > min_amplitude) * (final_amplitudes < max_amplitude)
        new_num_valids = np.sum(is_valid)
        if (new_num_valids - num_valids) > 0:
            nb_failures = self.max_failures
        else:
            nb_failures -= 1
        num_valids = new_num_valids
        do_loop = nb_failures > 0
        n_pass += 1
    sel = all_selections[:, :num_selection]
    amp = final_amplitudes[sel[0], sel[1]]
    lo, hi = self.amplitudes[sel[0], 0], self.amplitudes[sel[0], 1]
    return pd.DataFrame({"order": np.arange(num_selection), "pass": passes, "template": sel[0],
                         "sample_index": sel[1].astype(np.int64) + self.nbefore, "amplitude": amp, "pivot": pivots,
                         "set_size": set_sizes, "valid": (amp > lo) & (amp < hi)}), pd.DataFrame(history), blowup


rows, hists, blows, skips = [], [], [], []
out_csv = sys.argv[1]
for case in sys.argv[2:]:
    exp, w, frame, unit = case.split(":")
    w, frame, unit = int(w), int(frame), int(unit)
    run = f"{TD}/{S[exp]}/sortings_carry/main"
    cp_ = json.load(open(f"{run}/carry_params.json"))
    params = cr.CarryParams(**cp_["params"])
    drop = [c.strip(" '") for c in cp_["inputs"]["dropped_channels"].strip("[]").split(",") if c.strip()]
    W = np.load(f"{run}/whitening.npz")["W"]
    _, rec = cr._open(f"{run}/binary", W, drop)
    fs = int(rec.get_sampling_frequency())
    win_frames = int(params.window_s * fs)
    a0, b0 = w * win_frames, min((w + 1) * win_frames, rec.get_num_frames())
    win = rec.frame_slice(a0, b0)
    zb = np.load(f"{run}/carry/bankin_w{w:02d}.npz")
    bank = cr.Bank(zb["ids"], zb["group"], zb["T"])
    bounds = cr.amplitude_bounds(bank, zb["sigma"], params)
    templates = bank.templates(win, params.nbefore)
    k_u = int(np.flatnonzero(bank.ids == unit)[0])
    g = int(bank.group[k_u])
    groups = np.asarray(win.get_property("group")).astype(int)
    channels = np.flatnonzero(groups == g)
    units = np.flatnonzero(bank.group == g)
    sub = win.select_channels(np.asarray(win.channel_ids)[channels])
    node = matching_methods[params.method](sub, templates=group_templates(templates, units, channels),
                                           amplitudes=bounds[units])
    margin = node.get_margin()
    k = (frame - a0) // CHUNK
    st, en = k * CHUNK, min((k + 1) * CHUNK, b0 - a0)
    tr, lm, rm = get_chunk_with_margin(win._recording_segments[0], st, en, None, margin, add_zeros=True)
    x = np.ascontiguousarray(tr[:, channels])
    stock = node.compute_matching(x.copy(), st, en, 0)
    keep = (stock["sample_index"] >= margin) & (stock["sample_index"] < x.shape[0] - margin)
    stock = stock[keep]
    peak = frame - (a0 + st - margin) - params.nbefore
    t, hist, blow = omp_trace(node, x.copy(), (int(np.flatnonzero(units == k_u)[0]), int(peak)))
    t["frame"] = a0 + st - margin + t.sample_index
    t["unit"] = bank.ids[units[t.template]]
    t["in_chunk"] = (t.sample_index >= margin) & (t.sample_index < x.shape[0] - margin)
    t["copy"] = t.groupby(["template", "sample_index"]).cumcount()
    tv = t[t.valid & t.in_chunk & (t["copy"] == 0)].sort_values(["frame", "unit"])
    sv = pd.DataFrame({"frame": a0 + st - margin + stock["sample_index"].astype(np.int64),
                       "unit": bank.ids[units[stock["cluster_index"]]], "amplitude": stock["amplitude"]}
                      ).sort_values(["frame", "unit"])
    z = np.load(f"{run}/carry/spikes_w{w:02d}.npz")
    m = (z["frame"] >= a0 + st) & (z["frame"] < a0 + en) & np.isin(z["unit"], bank.ids[units])
    stored = pd.DataFrame({"frame": z["frame"][m], "unit": z["unit"][m], "a": z["a"][m], "reason": z["reason"][m]}
                          ).sort_values(["frame", "unit"])
    same_ts = len(tv) == len(sv) and (tv.frame.to_numpy() == sv.frame.to_numpy()).all() and \
        np.allclose(tv.amplitude.to_numpy(), sv.amplitude.to_numpy(), rtol=1e-5)
    same_ss = len(sv) == len(stored) and (sv.frame.to_numpy() == stored.frame.to_numpy()).all() and \
        np.allclose(sv.amplitude.to_numpy(), stored.a.to_numpy(), rtol=1e-4)
    print(f"{case}: tetrode {g + 1}, chunk {k}, {len(t)} selections, {int(t.valid.sum())} valid; "
          f"trace = stock: {same_ts}; stock = stored ({len(sv)} vs {len(stored)}): {same_ss}", flush=True)
    near = t[(t.frame - frame).abs() <= 2 * params.nbefore + params.nafter].copy()
    near["lag"] = near.frame - frame
    near["case"] = case
    near["is_case"] = (near.frame == frame) & (near.unit == unit)
    print(near[["order", "pass", "unit", "lag", "copy", "amplitude", "valid", "pivot", "set_size"]].to_string(index=False))
    print("the fit's atom after each solve that included it:")
    print(hist.to_string(index=False))
    t2, _, _ = omp_trace(node, x.copy(), (0, 0), skip_duplicates=True)
    t2["frame"] = a0 + st - margin + t2.sample_index
    t2["unit"] = bank.ids[units[t2.template]]
    in2 = (t2.sample_index >= margin) & (t2.sample_index < x.shape[0] - margin)
    v2 = t2[t2.valid & in2]
    j = tv.merge(v2, on=["frame", "unit"], how="outer", suffixes=("", "_skip"), indicator=True)
    both = j[j._merge == "both"]
    big = both.amplitude.abs() > 10
    print(f"skipping re-selected atoms: {len(t2)} selections, {len(v2)} valid in the chunk (stock {len(tv)}); "
          f"largest valid amplitude {v2.amplitude.max():.3g} (stock {tv.amplitude.max():.3g}); "
          f"valid in one run only: {int((j._merge != 'both').sum())}; of the {len(both)} in both, "
          f"{int((~big & ((both.amplitude - both.amplitude_skip).abs() > 0.05)).sum())} with stock amplitude "
          f"10 or less differ by over 0.05; the fit's atom: "
          f"{v2[(v2.frame == frame) & (v2.unit == unit)].amplitude.round(3).tolist()}")
    j.insert(0, "case", case)
    skips.append(j)
    if blow is not None:
        blow["frame"] = a0 + st - margin + blow.sample_index
        blow["unit"] = bank.ids[units[blow.template]]
        blow["lag"] = blow.frame - frame
        blow["copy"] = blow.groupby(["template", "sample_index"]).cumcount()
        blow["n_selections"] = len(t)
        print("the solve that first put the fit's atom over 100:")
        print(blow[["order", "unit", "lag", "copy", "pivot", "amplitude"]].to_string(index=False))
        blow.insert(0, "case", case)
        blows.append(blow)
    hist.insert(0, "case", case)
    hists.append(hist)
    rows.append(near)
pd.concat(rows).to_csv(out_csv, index=False)
pd.concat(hists).to_csv(out_csv.replace(".csv", "_history.csv"), index=False)
pd.concat(skips).to_csv(out_csv.replace(".csv", "_skip.csv"), index=False)
if blows:
    pd.concat(blows).to_csv(out_csv.replace(".csv", "_blowup.csv"), index=False)
