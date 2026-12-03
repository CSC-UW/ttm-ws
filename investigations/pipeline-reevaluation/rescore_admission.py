"""A finished carry's saved fits admitted again with the scores taken on other residuals, without matching again.

The carry scores each fit (spike_scores: snr and cos_pl of the residual plus the fit) on the residual left by every
fit circus-omp returned, admitted or not. Here, per window and tetrode of RUN, from the run's traces, its fits
(spikes_wNN.npz: frame, unit, a) and the bank it matched (bankin_wNN.npz and its sigma), with the run's parameters,
pulses and bad periods:
  carry      the carry's own scoring, recomputed (its reasons are checked against the saved ones)
  admitted   scored on the residual left by the fits the carry admitted, then admitted again (one rescore)
  mf45       scored on the residual left by the fits the carry admitted and the fits whose own size puts them at or
             over the snr floor (a x template norm / sigma >= snr_floor), then admitted again (one rescore)
  snr45      as mf45 with the fits whose carry snr is at or over the snr floor
Templates and fits are the carry's, so each variant is a replay: a carry run with it would rebuild its templates from
other spikes. Each variant is written as OUT/<run name>__<variant>/ with carry/spikes_wNN.npz (frame, unit, a, snr,
cos_pl, reason, reason_carry), the run's bank files and carry_params.json linked, for score.py and score_pulses.py.
~/projects/ttm-ws/.venv/bin/python rescore_admission.py RUN OUT [--windows 0-11] [--jobs 12]
"""
import argparse
import ast
import glob
import json
import os
import pathlib

import numpy as np
from joblib import Parallel, delayed
from ttm import capture as cp
from ttm import carry as cr

VARIANTS = ("carry", "admitted", "mf45", "snr45")


def setup(run):
    cpj = json.load(open(f"{run}/carry_params.json"))
    inp = cpj["inputs"]
    params = cr.CarryParams(**{k: v for k, v in cpj["params"].items() if k in cr.CarryParams.__dataclass_fields__})
    drop = ast.literal_eval(inp["dropped_channels"]) if inp.get("dropped_channels") else []
    _, rec = cr._open(inp["binary"], np.load(inp["whitening"])["W"], drop)
    fs = rec.get_sampling_frequency()
    pulses = cr.read_pulses(inp["pulses"], fs) if inp.get("pulses") else None
    bad = cr.read_bad_periods(inp["bad_periods"], fs) if inp.get("bad_periods") else {}
    return params, rec, fs, pulses, bad


def job(run, w, g, idx, frame, k, a_fit, T, sigma):
    params, rec, fs, pulses, bad = setup(run)
    win = int(params.window_s * fs)
    a = w * win
    b = min(a + win, rec.get_num_frames())
    x = cp.load_tetrode_traces(rec, g, a, b)
    noise, _ = cp.noise_mad_excised(x)
    o = np.argsort(frame, kind="stable")
    fr, lab, amp = frame[o], k[o], a_fit[o]
    fl = fr - a
    tn = np.sqrt((T.astype(np.float64) ** 2).sum(axis=(1, 2)))

    def score_admit(model_amps):
        sc = cr.spike_scores(x, fl, lab, model_amps, T, noise, sigma, params.nbefore, params.nafter)
        reason, _ = cr.admit(fr, lab, amp, sc["snr"], sc["cos_pl"], len(T), params, fs=fs, a=a, n_frames=b - a,
                             pulses=pulses, bad=bad.get(int(g), []))
        return reason, sc["snr"], sc["cos_pl"]

    out = {"carry": score_admit(amp)}
    r0, snr0 = out["carry"][0], out["carry"][1]
    out["admitted"] = score_admit(np.where(r0 == 0, amp, 0.0))
    big = amp * tn[lab] / sigma[lab] >= params.snr_floor
    out["mf45"] = score_admit(np.where((r0 == 0) | big, amp, 0.0))
    out["snr45"] = score_admit(np.where((r0 == 0) | (snr0 >= params.snr_floor), amp, 0.0))
    inv = np.empty_like(o)
    inv[o] = np.arange(o.size)
    return w, idx, {v: tuple(arr[inv] for arr in out[v]) for v in VARIANTS}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("run")
    ap.add_argument("out")
    ap.add_argument("--windows", default=None)
    ap.add_argument("--jobs", type=int, default=12)
    args = ap.parse_args()
    run = args.run.rstrip("/")
    name = os.path.basename(run)
    ws = sorted(int(pathlib.Path(f).stem[8:]) for f in glob.glob(f"{run}/carry/spikes_w*.npz"))
    if args.windows:
        lo, hi = (int(v) for v in args.windows.split("-"))
        ws = [w for w in ws if lo <= w <= hi]
    params, rec, fs, _, _ = setup(run)
    groups = np.asarray(rec.get_property("group")).astype(int)
    nch = {int(g): int((groups == g).sum()) for g in np.unique(groups)}
    Z, jobs = {}, []
    for w in ws:
        z = np.load(f"{run}/carry/spikes_w{w:02d}.npz")
        bk = np.load(f"{run}/carry/bankin_w{w:02d}.npz")
        Z[w] = {c: z[c] for c in ("frame", "unit", "a", "reason")}
        k_of = {int(u): i for i, u in enumerate(bk["ids"])}
        kk = np.array([k_of[int(u)] for u in Z[w]["unit"]], np.int64)
        for g in sorted(set(bk["group"].astype(int).tolist())):
            gi = np.flatnonzero(bk["group"] == g)
            m = np.flatnonzero(bk["group"][kk] == g)
            if m.size:
                jobs.append(delayed(job)(run, w, g, m, Z[w]["frame"][m], np.searchsorted(gi, kk[m]), Z[w]["a"][m],
                                         bk["T"][gi][:, :, :nch[g]], bk["sigma"][gi]))
    res = {w: {v: {c: np.full(Z[w]["frame"].size, np.nan if c != "reason" else -1, dtype=float if c != "reason"
                               else np.int8) for c in ("reason", "snr", "cos_pl")} for v in VARIANTS} for w in ws}
    for w, idx, out in Parallel(n_jobs=args.jobs)(jobs):
        for v in VARIANTS:
            for c, arr in zip(("reason", "snr", "cos_pl"), out[v]):
                res[w][v][c][idx] = arr
    for v in VARIANTS:
        d = pathlib.Path(args.out) / f"{name}__{v}"
        (d / "carry").mkdir(parents=True, exist_ok=True)
        if not (d / "carry_params.json").exists():
            os.symlink(f"{run}/carry_params.json", d / "carry_params.json")
        for f in glob.glob(f"{run}/carry/bank*_w*.npz"):
            t = d / "carry" / os.path.basename(f)
            if not t.exists():
                os.symlink(f, t)
        for w in ws:
            r = res[w][v]
            np.savez(d / "carry" / f"spikes_w{w:02d}.npz", frame=Z[w]["frame"], unit=Z[w]["unit"], a=Z[w]["a"],
                     snr=r["snr"], cos_pl=r["cos_pl"], reason=r["reason"], reason_carry=Z[w]["reason"])
    for w in ws:
        rc, r0 = Z[w]["reason"], res[w]["carry"]["reason"]
        print(f"w{w:02d}: carry reasons recomputed equal to saved: {np.mean(rc == r0):.6f}; accepted "
              + ", ".join(f"{v} {int((res[w][v]['reason'] == 0).sum()):,}" for v in VARIANTS), flush=True)


if __name__ == "__main__":
    main()
