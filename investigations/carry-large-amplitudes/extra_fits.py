"""The accepted fits one carry run has and another lacks, looked at on the whitened traces both ran on.

For each window given and each tetrode of TT4 to TT12, the fits of run B accepted for a unit are split
into shared (run A accepted the paired unit within TOL samples) and B-only, and likewise for run A.
Units are paired as in compare_runs.py (`<prefix>_pairs.csv`). For each B-only fit:
- what run A had within TOL samples: a fit of the paired unit that it did not accept (and why), an
  accepted fit of another unit, a fit of another unit that it did not accept, or nothing;
- its own scores as stored (amplitude over the unit's median accepted amplitude in the window, snr,
  peeled cosine);
- its scores in run A's model: run A's residual (the traces less every fit of run A, as the carry's
  scoring computes it) with run A's fits of the paired unit within TOL samples added back, projected
  on run B's template of the unit at run B's frame; snr over run B's matched-filter noise for the
  unit, and the cosine;
- the interval to the nearest shared fit of the same unit, and whether run B accepted a fit of another
  unit of the tetrode within 15 samples (0.5 ms).
The same for A-only fits in run B's model, for shared fits (in run A's model), and for N_RANDOM random
frames per tetrode and window in run A's residual, each projected on one of the tetrode's templates in
turn. The interval for shared fits is to the nearest other shared fit of the unit.

Arguments: session folder name, run A, run B, results folder holding <prefix>_pairs.csv, prefix, scratch
folder for the per-fit tables and example snippets, then the windows. Writes <prefix>_extra_fits.csv
(per class and window) and <prefix>_extra_fits_status.csv (other-run status counts) to the results folder,
and extra_fits_wNN_TTn.parquet (per-fit tables) and extra_fits_wNN_TTn.npz (example snippets) to the
scratch folder."""
import ast
import json
import pathlib
import sys

import numpy as np
import pandas as pd
from joblib import Parallel, delayed

from ttm import capture as cp
from ttm import carry as tc

SESSION, RA, RB, RES, PRE, SCRATCH = sys.argv[1:7]
WINDOWS = [int(w) for w in sys.argv[7:]]
B = f"/nvme/neuropixels/tetrode_data/{SESSION}/sortings_carry"
TOL = 9
COINC = 15
N_RANDOM = 20000
NB, NA = 30, 60
GROUPS = range(3, 12)
FS = 30000
WIN = 1800 * FS


def pair_maps():
    p = pd.read_csv(f"{RES}/{PRE}_pairs.csv").dropna(subset=[RA, RB])
    a, b = p[RA].astype(int).to_numpy(), p[RB].astype(int).to_numpy()
    return dict(zip(b, a)), dict(zip(a, b))


B_TO_A, A_TO_B = pair_maps()


def run_window(run, w, g, nch):
    z = np.load(f"{B}/{run}/carry/spikes_w{w:02d}.npz")
    bk = np.load(f"{B}/{run}/carry/bankin_w{w:02d}.npz")
    gi = np.flatnonzero(bk["group"] == g)
    ids = bk["ids"][gi]
    m = np.isin(z["unit"], ids)
    d = {k: z[k][m] for k in ("frame", "unit", "a", "snr", "cos_pl", "reason")}
    d["label"] = np.searchsorted(ids, d["unit"]) if np.all(np.diff(ids) > 0) else \
        np.array([int(np.flatnonzero(ids == u)[0]) for u in d["unit"]])
    d["ids"], d["T"], d["sigma"] = ids, bk["T"][gi][:, :, :nch].astype(np.float32), bk["sigma"][gi]
    return d


def residual(x, d, a0):
    model = np.zeros_like(x)
    tc.add_spikes(model, d["frame"] - a0, d["label"], d["a"].astype(np.float32), d["T"], NB)
    return x - model


def nearest(sorted_ref, q):
    """Index into sorted_ref of the nearest value to each q, and the absolute distance."""
    if sorted_ref.size == 0:
        return np.zeros(q.size, np.int64), np.full(q.size, 10**12)
    j = np.clip(np.searchsorted(sorted_ref, q), 1, max(sorted_ref.size - 1, 1))
    j0 = np.clip(j - 1, 0, sorted_ref.size - 1)
    j = np.clip(j, 0, sorted_ref.size - 1)
    use = np.abs(sorted_ref[j] - q) < np.abs(sorted_ref[j0] - q)
    k = np.where(use, j, j0)
    return k, np.abs(sorted_ref[k] - q)


def in_context(resid_o, o, frames, units_o, t, sigma, a0):
    """Scores of spikes at `frames` with templates `t` (n, ns, nc) in the other run's residual, its fits of
    the paired units (`units_o`, -1 for none) within TOL samples added back."""
    fl = frames - a0
    ok = (fl >= NB + TOL) & (fl + NA + TOL <= resid_o.shape[0])
    snr, cos = np.full(frames.size, np.nan), np.full(frames.size, np.nan)
    fl, t, sigma, units_o = fl[ok], t[ok], sigma[ok], units_o[ok]
    pl = cp.snippets(resid_o, fl, nbefore=NB, nafter=NA).astype(np.float64)
    of, ou = o["frame"] - a0, o["unit"]
    order = np.argsort(of, kind="stable")
    of_s = of[order]
    for i in range(fl.size):
        if units_o[i] < 0:
            continue
        lo, hi = np.searchsorted(of_s, fl[i] - TOL), np.searchsorted(of_s, fl[i] + TOL, side="right")
        for k in order[lo:hi]:
            if ou[k] == units_o[i]:
                s = of[k] - fl[i]
                tt = o["T"][o["label"][k]] * o["a"][k]
                a_, b_ = max(0, s), min(NB + NA, NB + NA + s)
                pl[i, a_:b_] += tt[a_ - s:b_ - s]
    tn = np.sqrt((t.astype(np.float64) ** 2).sum(axis=(1, 2)))
    proj = np.einsum("ntc,ntc->n", pl, t) / tn
    snr[ok] = proj / sigma
    cos[ok] = proj / np.maximum(np.sqrt(np.einsum("ntc,ntc->n", pl, pl)), 1e-12)
    return snr, cos


def classify(own, other, map_to_other):
    """For own's accepted fits: whether other accepted the paired unit within TOL, and other's status."""
    acc = own["reason"] == 0
    idx = np.flatnonzero(acc)
    paired = np.array([map_to_other.get(int(u), -1) for u in own["unit"][idx]])
    shared = np.zeros(idx.size, bool)
    status = np.full(idx.size, "none", dtype=object)
    o_acc = other["reason"] == 0
    for u in np.unique(paired):
        if u < 0:
            continue
        m = paired == u
        ref = np.sort(other["frame"][o_acc & (other["unit"] == u)])
        _, d = nearest(ref, own["frame"][idx[m]])
        shared[m] = d <= TOL
    of = other["frame"]
    order = np.argsort(of, kind="stable")
    of_s = of[order]
    for j in np.flatnonzero(~shared):
        f = own["frame"][idx[j]]
        lo, hi = np.searchsorted(of_s, f - TOL), np.searchsorted(of_s, f + TOL, side="right")
        cand = order[lo:hi]
        if cand.size == 0:
            continue
        same = cand[other["unit"][cand] == paired[j]]
        if same.size:
            k = same[np.argmin(np.abs(of[same] - f))]
            r = int(other["reason"][k])
            status[j] = {1: "same_unit_snr_or_floor", 2: "same_unit_shape", 3: "same_unit_refractory",
                         5: "same_unit_bad_period"}.get(r, f"same_unit_reason_{r}")
        elif o_acc[cand].any():
            status[j] = "other_unit_accepted"
        else:
            status[j] = "other_unit_not_accepted"
    return idx, paired, shared, status


def job(w, g):
    plain, rec = tc._open(f"{B}/{RA}/binary", np.load(f"{B}/{RA}/whitening.npz")["W"], DROP)
    nch = tc._n_channels(rec)[g]
    a0 = w * WIN
    b0 = min(a0 + WIN, rec.get_num_frames())
    x = cp.load_tetrode_traces(rec, g, a0, b0)
    R = {r: run_window(r, w, g, nch) for r in (RA, RB)}
    res = {r: residual(x, R[r], a0) for r in (RA, RB)}
    rows, keep = [], {}
    for own, oth, mp in ((RB, RA, B_TO_A), (RA, RB, A_TO_B)):
        d, o = R[own], R[oth]
        idx, paired, shared, status = classify(d, o, mp)
        acc = d["reason"] == 0
        med = {u: np.median(d["a"][acc & (d["unit"] == u)]) for u in np.unique(d["unit"][acc])}
        t = d["T"][d["label"][idx]]
        sig = d["sigma"][d["label"][idx]]
        snr_o, cos_o = in_context(res[oth], o, d["frame"][idx], np.where(shared | (status != "none"), paired, -1),
                                  t, sig, a0)
        fr_acc = d["frame"][idx]
        gap = np.full(idx.size, np.nan)
        for u in np.unique(d["unit"][idx]):
            m = d["unit"][idx] == u
            ref = np.sort(fr_acc[m & shared])
            if ref.size < 2:
                continue
            q = fr_acc[m]
            k, dist = nearest(ref, q)
            sh = shared[m]
            if sh.any():
                k2 = np.searchsorted(ref, q[sh])
                left = np.where(k2 > 0, np.abs(q[sh] - ref[np.clip(k2 - 1, 0, ref.size - 1)]), 10**12)
                right = np.where(k2 + 1 < ref.size, np.abs(ref[np.clip(k2 + 1, 0, ref.size - 1)] - q[sh]), 10**12)
                dist = dist.astype(float)
                dist[sh] = np.minimum(left, right)
            gap[m] = dist / FS * 1e3
        coinc = np.zeros(idx.size, bool)
        acc_idx = np.flatnonzero(acc)
        acc_fr, acc_un = d["frame"][acc_idx], d["unit"][acc_idx]
        o2 = np.argsort(acc_fr, kind="stable")
        acc_fr_s, acc_un_s = acc_fr[o2], acc_un[o2]
        for j in range(idx.size):
            f = d["frame"][idx[j]]
            lo, hi = np.searchsorted(acc_fr_s, f - COINC), np.searchsorted(acc_fr_s, f + COINC, side="right")
            coinc[j] = (acc_un_s[lo:hi] != d["unit"][idx[j]]).any()
        tab = pd.DataFrame({"run": own, "w": w, "tetrode": g + 1, "unit": d["unit"][idx], "frame": d["frame"][idx],
                            "shared": shared, "status": status,
                            "a_rel": d["a"][idx] / np.array([med[u] for u in d["unit"][idx]]),
                            "snr": d["snr"][idx], "cos_pl": d["cos_pl"][idx],
                            "snr_other": snr_o, "cos_other": cos_o, "gap_ms": gap, "coincident": coinc})
        rows.append(tab)
    # random frames in run A's residual
    rng = np.random.default_rng(w * 100 + g)
    fl = rng.integers(NB + TOL, x.shape[0] - NA - TOL, N_RANDOM)
    lab = rng.integers(0, len(R[RA]["ids"]), N_RANDOM)
    snr_r, cos_r = in_context(res[RA], R[RA], fl + a0, np.full(N_RANDOM, -1), R[RA]["T"][lab], R[RA]["sigma"][lab], a0)
    rows.append(pd.DataFrame({"run": "random", "w": w, "tetrode": g + 1, "unit": R[RA]["ids"][lab], "frame": fl + a0,
                              "shared": False, "status": "random", "snr_other": snr_r, "cos_other": cos_r}))
    out = pd.concat(rows, ignore_index=True)
    out.to_parquet(f"{SCRATCH}/extra_fits_w{w:02d}_TT{g + 1}.parquet")
    # example snippets: whitened traces around up to 40 B-only and 40 shared fits per unit
    ex = {}
    tb = out[out.run == RB]
    for u in np.unique(tb.unit):
        for kind, m in (("only", ~tb.shared), ("shared", tb.shared)):
            f = tb.frame[(tb.unit == u) & m].to_numpy()
            f = f[(f - a0 >= 150) & (f - a0 + 150 <= x.shape[0])]
            if f.size == 0:
                continue
            f = np.sort(rng.choice(f, min(40, f.size), replace=False))
            ex[f"{kind}_{u}_frames"] = f
            ex[f"{kind}_{u}_x"] = cp.snippets(x, f - a0, nbefore=150, nafter=150)
            ex[f"{kind}_{u}_resA"] = cp.snippets(res[RA], f - a0, nbefore=150, nafter=150)
            ex[f"{kind}_{u}_resB"] = cp.snippets(res[RB], f - a0, nbefore=150, nafter=150)
    for r in (RA, RB):
        ex[f"T_{r}"], ex[f"ids_{r}"] = R[r]["T"], R[r]["ids"]
    np.savez_compressed(f"{SCRATCH}/extra_fits_w{w:02d}_TT{g + 1}.npz", **ex)
    return out


DROP = ast.literal_eval(json.loads(pathlib.Path(f"{B}/{RB}/carry_params.json").read_text())["inputs"]["dropped_channels"])
pathlib.Path(SCRATCH).mkdir(parents=True, exist_ok=True)
tabs = Parallel(n_jobs=9)(delayed(job)(w, g) for w in WINDOWS for g in GROUPS)
T = pd.concat(tabs, ignore_index=True)


def summary(df):
    return pd.Series({
        "fits": len(df),
        "a_rel_median": df.a_rel.median(), "snr_median": df.snr.median(), "cos_pl_median": df.cos_pl.median(),
        "snr_other_median": df.snr_other.median(), "cos_other_median": df.cos_other.median(),
        "pass_in_other": ((df.snr_other >= 4.5) & (df.cos_other >= 0.5)).mean(),
        "gap_under_3ms": (df.gap_ms < 3).mean(), "gap_under_10ms": (df.gap_ms < 10).mean(),
        "coincident": df.coincident.mean() if "coincident" in df and df.coincident.notna().any() else np.nan})


T["kind"] = np.where(T.run == "random", "random", np.where(T.shared, T.run + "_shared", T.run + "_only"))
S = T.groupby(["w", "kind"]).apply(summary, include_groups=False).reset_index()
st = T[~T.shared & (T.run != "random")].groupby(["w", "run", "status"]).size().rename("fits").reset_index()
S.to_csv(f"{RES}/{PRE}_extra_fits.csv", index=False, float_format="%.4f")
st.to_csv(f"{RES}/{PRE}_extra_fits_status.csv", index=False)
pd.set_option("display.width", 250)
print(S.to_string())
print(st.to_string())
