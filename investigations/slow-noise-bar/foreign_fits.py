"""Fits of foreign templates added to a tetrode's bank on pieces of a run's whitened traces, at the
run's noise bar ("main") and at that bar times a ttm-sort --noise-scale table ("table").

Donors are units of the run on the other tetrodes (units it flags periodic left out). For each
recipient tetrode and each band of BANDS, one donor is chosen once for all pieces: among the units
whose median, over the pieces' windows, of the largest max-shift cosine to the recipient's matched
templates falls in the band, the one matched in the most of those windows (ties drawn at random).
In each piece's window its template is that window's (bankin_wNN.npz), its channels put on the
recipient's in their order and scaled to the median norm of the recipient's templates there. Its
sigma is its window_noise over the whole window, as the carry measures a unit's (the recipient's
units' are checked against bankin's), and its amplitude reference is 1 in every piece and bar.

On the native traces of each piece, circus-omp, spike_scores and admit run as in surrogate_fits.py
with the bank alone ("bank") and with the bank and the donors ("foreign"), at both bars. A donor's
accepted fit is "held" when the bank alone accepted a fit within MATCH samples on the tetrode at
that bar, and "new" otherwise. "snr_only" counts fits with snr and cos_pl at or above their floors,
whatever the relative floor and the 1.5 ms rule say.

A fit of a donor is not a spike of any unit of the recipient's bank. It may be a spike of a cell
the bank does not hold, or no spike.

Usage: foreign_fits.py RUN SCALE_CSV PIECES.csv OUT_PREFIX [--tetrodes 4 ... 12] [--seconds 60]
    [--seed 0] [--jobs 9]
Writes OUT_PREFIX_donors.csv (recipient, band, donor tetrode and unit, median cosine, windows),
OUT_PREFIX.csv (per piece, tetrode, template, run and bar: cosine, norm over sigma, sigma, fits,
fits by reason, snr_only, held and new; sigma_piece, mf_noise over the piece itself, and
bar_in_piece_noise, the snr floor times sigma over sigma_piece; noise_dev, the recipient's largest
relative difference between window_noise here and bankin's sigma) and OUT_PREFIX_times.npz (each
accepted fit's window, tetrode, run, bar, template id, foreign ids being -1 - band, frame in the
store, snr and held).
"""
import argparse
import dataclasses
import pathlib

import numpy as np
import pandas as pd
from joblib import Parallel, delayed
from spikeinterface.core import NumpyRecording
from spikeinterface.core.node_pipeline import run_node_pipeline

from surrogate_fits import REASONS, amp_refs, setup
from ttm import capture as cp
from ttm import carry as cr
from ttm.matching import PerGroupMatching
from ttm.tracking import cosine_from_templates

BANDS = [(0.0, 0.5), (0.5, 0.65), (0.65, 0.8)]
MATCH = 5


def n_channels(rec, g):
    return int((np.asarray(rec.get_property("group")).astype(int) == g).sum())


def best_cos(t, own, shift):
    return max(cosine_from_templates(t, o, max_shift_samples=shift) for o in own)


def choose_donors(run, windows, tetrodes, periodic, nch, shift, seed):
    rows = []
    for tt in tetrodes:
        cos = {}
        for w in windows:
            zb = np.load(run / "carry" / f"bankin_w{w:02d}.npz")
            own = zb["T"][(zb["group"] == tt - 1) & zb["matched"]][:, :, :nch[tt - 1]]
            if not len(own):
                continue
            for k in np.flatnonzero((zb["group"] != tt - 1) & zb["matched"] & ~np.isin(zb["ids"], list(periodic))):
                cos.setdefault(int(zb["ids"][k]), (int(zb["group"][k]) + 1, []))[1].append(
                    best_cos(zb["T"][k][:, :nch[tt - 1]], own, shift))
        rng = np.random.default_rng([seed, tt])
        for i, (lo, hi) in enumerate(BANDS):
            pool = [(len(c), uid, g, float(np.median(c))) for uid, (g, c) in cos.items() if lo <= np.median(c) < hi]
            if not pool:
                continue
            most = max(q[0] for q in pool)
            top = sorted(q for q in pool if q[0] == most)
            n, uid, g, med = top[int(rng.integers(len(top)))]
            rows.append(dict(tetrode=tt, band=i, donor_tetrode=g, donor_unit=uid, median_cos=med, windows=n))
    return pd.DataFrame(rows)


def match(win, bank, sigma, ref, x, noise, params, p, a, fs):
    bounds = cr.amplitude_bounds(bank, sigma, params)
    node = PerGroupMatching(win, bank.templates(win, params.nbefore), method=params.method,
                            amplitudes=bounds, select_within_bounds=params.gated_selection)
    sp = run_node_pipeline(win, [node], {"n_jobs": 1, "chunk_duration": "1s", "progress_bar": False},
                           job_name="match", squeeze_output=True, names=["spikes"])
    node.clean()
    o = np.argsort(sp["sample_index"], kind="stable")
    fl = sp["sample_index"][o].astype(np.int64)
    lab = sp["cluster_index"][o].astype(np.int64)
    amp = cr.guard_amplitudes(sp["amplitude"][o].astype(np.float64), params)
    nch = x.shape[1]
    sc = cr.spike_scores(x, fl, lab, amp, bank.T[:, :, :nch], noise, sigma, params.nbefore, params.nafter)
    reason, _ = cr.admit(fl + a, lab, amp / ref[lab], sc["snr"], sc["cos_pl"], len(bank.ids), p, fs=fs, a=a,
                         n_frames=x.shape[0])
    snr_only = (sc["snr"] >= params.snr_floor) & (sc["cos_pl"] >= params.cos_floor)
    return fl + a, lab, reason, snr_only, sc["snr"]


def near(t, other):
    if other.size == 0 or t.size == 0:
        return np.zeros(t.size, bool)
    j = np.searchsorted(other, t)
    lo = np.abs(t - other[np.clip(j - 1, 0, other.size - 1)])
    hi = np.abs(other[np.clip(j, 0, other.size - 1)] - t)
    return np.minimum(lo, hi) <= MATCH


def one(run, w, off, tt, scale, refs, donors, seconds):
    params, inp, drop = setup(run)
    _, rec = cr._open(inp["binary"], np.load(inp["whitening"])["W"], drop)
    fs = rec.get_sampling_frequency()
    wf = int(params.window_s * fs)
    a = w * wf + int(round(off * fs))
    b = a + int(seconds * fs)
    zb = np.load(run / "carry" / f"bankin_w{w:02d}.npz")
    keep = (zb["group"] == tt - 1) & zb["matched"]
    if not keep.any():
        return [], []
    nch = n_channels(rec, tt - 1)
    width = zb["T"].shape[2]
    T_own = zb["T"][keep][:, :, :nch].astype(np.float64)
    wa, wb = w * wf, min((w + 1) * wf, rec.get_num_frames())
    noise_dev = float(np.max(np.abs(cr.window_noise(rec, tt - 1, wa, wb, T_own, params) / zb["sigma"][keep] - 1)))
    target = float(np.median(np.sqrt((T_own ** 2).sum(axis=(1, 2)))))

    fors = []
    for d in donors.itertuples():
        k = np.flatnonzero((zb["ids"] == d.donor_unit) & zb["matched"])
        if k.size:
            t = zb["T"][k[0]][:, :nch].astype(np.float64)
            fors.append(dict(band=int(d.band), donor_tetrode=int(d.donor_tetrode), donor_unit=int(d.donor_unit),
                             cos=best_cos(t, T_own, params.max_shift_samples), T=t * target / np.linalg.norm(t)))
    T_for = np.array([f["T"] for f in fors]).reshape(len(fors), *T_own.shape[1:])
    sig_for = cr.window_noise(rec, tt - 1, wa, wb, T_for, params) if fors else np.zeros(0)

    x = cp.load_tetrode_traces(rec, tt - 1, a, b)
    noise, _ = cp.noise_mad_excised(x)
    chan = np.asarray(rec.channel_ids)[cp.tetrode_channel_indices(rec, tt - 1)]
    win = NumpyRecording([x], sampling_frequency=fs, channel_ids=chan)
    win.set_channel_locations(rec.get_channel_locations(channel_ids=chan))
    win.set_property("group", np.full(chan.size, tt - 1))
    p = dataclasses.replace(params, rel_min_lead=10 ** 12)

    def bank_of(T):
        Tw = np.zeros((len(T), T.shape[1], width), np.float32)
        Tw[:, :, :nch] = T
        return Tw

    own_ids = zb["ids"][keep].astype(np.int64)
    for_ids = np.array([-1 - f["band"] for f in fors], np.int64)
    runs = {"bank": (own_ids, bank_of(T_own), zb["sigma"][keep]),
            "foreign": (np.concatenate([own_ids, for_ids]), bank_of(np.concatenate([T_own, T_for])),
                        np.concatenate([zb["sigma"][keep], sig_for]))}
    rows, kept, bank_acc = [], [], {}
    for name, (ids, Tw, sig0) in runs.items():
        bank = cr.Bank(ids, np.full(len(ids), tt - 1), Tw)
        sig_piece = cr.mf_noise(x, Tw[:, :, :nch])
        for bar in ("main", "table"):
            sigma = sig0 * (scale[(w, tt - 1)] if bar == "table" else 1.0)
            ref = np.concatenate([refs[bar][keep], np.ones(len(ids) - int(keep.sum()))])
            fr, lab, reason, snr_only, snr = match(win, bank, sigma, ref, x, noise, params, p, a, fs)
            acc = reason == 0
            if name == "bank":
                bank_acc[bar] = fr[acc]
            held = near(fr, bank_acc[bar]) if name == "foreign" else np.zeros(fr.size, bool)
            for j, uid in enumerate(ids):
                m = lab == j
                f = next((f for f in fors if -1 - f["band"] == uid), {})
                rows.append(dict(window=w, offset_s=off, tetrode=tt, unit=int(uid), run=name, bar=bar,
                                 seconds=seconds, band=f.get("band", -1), donor_tetrode=f.get("donor_tetrode", 0),
                                 donor_unit=f.get("donor_unit", -1), cos=f.get("cos", np.nan),
                                 norm_over_sigma=float(np.linalg.norm(Tw[j])) / float(sigma[j]),
                                 sigma=float(sigma[j]), sigma_piece=float(sig_piece[j]),
                                 bar_in_piece_noise=params.snr_floor * float(sigma[j]) / float(sig_piece[j]),
                                 noise_dev=noise_dev, fits=int(m.sum()),
                                 snr_only=int(np.sum(m & snr_only)), held=int(np.sum(m & acc & held)),
                                 new=int(np.sum(m & acc & ~held)),
                                 **{rn: int(np.sum(m & (reason == r))) for r, rn in REASONS.items()}))
            kept.append(dict(window=w, tetrode=tt, run=name, bar=bar, unit=ids[lab[acc]], frame=fr[acc],
                             snr=snr[acc], held=held[acc]))
    return rows, kept


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("run", type=pathlib.Path)
    ap.add_argument("scale")
    ap.add_argument("pieces")
    ap.add_argument("out")
    ap.add_argument("--tetrodes", type=int, nargs="+", default=list(range(4, 13)))
    ap.add_argument("--seconds", type=float, default=60.0)
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--jobs", type=int, default=9)
    args = ap.parse_args()
    params, inp, drop = setup(args.run)
    rec = cr.open_sorting_recording(inp["binary"], drop)
    fs = rec.get_sampling_frequency()
    wf = int(params.window_s * fs)
    pulses = cr.read_pulses(inp["pulses"], fs) if inp["pulses"] != "None" else None
    bad = cr.read_bad_periods(inp["bad_periods"], fs) if inp["bad_periods"] != "None" else {}
    scale = cr.read_noise_scale(args.scale)
    locks = pd.read_csv(args.run / "periodic_locks.csv")
    periodic = set(locks.unit_id[locks.is_periodic.astype(bool)].astype(int))
    pieces = pd.read_csv(args.pieces)
    nch = {g: n_channels(rec, g) for g in range(16)}
    donors = choose_donors(args.run, sorted(set(pieces.window.astype(int))), args.tetrodes, periodic, nch,
                           params.max_shift_samples, args.seed)
    donors.to_csv(f"{args.out}_donors.csv", index=False)
    print(donors.to_string(index=False), flush=True)
    jobs = []
    for pc in pieces.itertuples():
        w = int(pc.window)
        zb = dict(np.load(args.run / "carry" / f"bankin_w{w:02d}.npz"))
        z = dict(np.load(args.run / "carry" / f"spikes_w{w:02d}.npz"))
        sig = {"main": zb["sigma"], "table": zb["sigma"] * np.array([scale[(w, int(g))] for g in zb["group"]])}
        refs = {bar: amp_refs(z, zb, s, params, fs=fs, a=w * wf, pulses=pulses, bad=bad) for bar, s in sig.items()}
        jobs += [delayed(one)(args.run, w, float(pc.offset_s), tt, scale, refs, donors[donors.tetrode == tt],
                              args.seconds) for tt in args.tetrodes]
    out = Parallel(n_jobs=args.jobs)(jobs)
    rows = pd.DataFrame([r for part in out for r in part[0]])
    rows = rows.merge(pieces[["window", "offset_s", "kind"]], on=["window", "offset_s"])
    rows.to_csv(f"{args.out}.csv", index=False)
    kept = [k for part in out for k in part[1]]
    n = np.array([k["frame"].size for k in kept], np.int64)
    np.savez(f"{args.out}_times.npz",
             **{c: np.repeat([k[c] for k in kept], n) for c in ("window", "tetrode", "run", "bar")},
             unit=np.concatenate([k["unit"] for k in kept]).astype(np.int64),
             frame=np.concatenate([k["frame"] for k in kept]).astype(np.int64),
             snr=np.concatenate([k["snr"] for k in kept]).astype(np.float32),
             held=np.concatenate([k["held"] for k in kept]))


if __name__ == "__main__":
    main()
