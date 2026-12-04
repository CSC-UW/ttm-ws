"""circus-omp's time and fits against the carry's matcher floor, on a run's native windows.

The pinned circus-omp selects, at each time, the template with the largest projection when its amplitude estimate
is over 0.25, whatever the amplitude bounds; the bounds (``amplitude_bounds``: max(match_amp_floor,
match_snr_floor x sigma / template norm)) only set when it stops (5 rounds without a new fit inside the bounds)
and which fits it returns. The selections timed (``--selections``, default stock and gated):
"stock", the pin's circus-omp with ``select_within_bounds=False``; "gated", with ``select_within_bounds=True`` (fork
commit 05ac652df; omp_gated.py before it), where a template is selected only when its amplitude estimate is over
max(0.25, its lower bound), checked after the best template and the peaks are picked; "gated_before", the same
threshold checked before picking (omp_masked.py's "circus-omp-masked"), so templates under it are left out of the
argmax over templates and the maximum filter. From pin c8d111d22 (2026-12-04) "gated" is checked before picking,
the same as "gated_before", which needs omp_masked.py and so the pin at 05ac652df. With ``--repeats N`` each floor runs every selection N times in turn
(interleaved, so changes in machine load fall on all of them); the admission columns come from the first repeat.

For each given window and tetrode, on SECONDS of the run's whitened traces from OFFSET seconds into the window,
with the bank the run matched in that window (bankin_wNN.npz and its sigma), and for each floor and selection:
matching time on one core (templates prepared beforehand), fits returned, and the carry's admission on the
chunk (spike_scores and admit, without pulses or bad periods). Fits and admitted spikes are compared with the first
selection given at the first floor: shares of its admitted spikes kept (same unit within 1 sample) and of the
variant's admitted spikes it does not have, and the 1st, 50th and 99th percentiles of the amplitude ratio over
the kept ones.
~/projects/ttm-ws/.venv/bin/python matcher_floor_timing.py RUN OUT.csv [--windows 5 30] [--tetrodes 3 4 9 10 13]
    [--floors 2.5 3.5 4.0 4.5] [--seconds 60] [--offset 600] [--jobs 16] [--selections stock gated gated_before]
    [--repeats 1]
"""
import argparse
import ast
import json
import time

import numpy as np
import pandas as pd
from joblib import Parallel, delayed
from spikeinterface.core.node_pipeline import run_node_pipeline
from ttm import capture as cp
from ttm import carry as cr
from ttm.matching import PerGroupMatching


def pair(x, y, span):
    """Index into y of the fit of the same unit within 1 sample of each fit of x, or -1."""
    kx, ky = x[1] * span + x[0], y[1] * span + y[0]
    oy = np.argsort(ky)
    sy = ky[oy]
    idx = np.full(kx.size, -1)
    for d in (0, -1, 1):
        if sy.size:
            i = np.clip(np.searchsorted(sy, kx + d), 0, sy.size - 1)
            m = (idx < 0) & (sy[i] == kx + d)
            idx[m] = oy[i[m]]
    return idx


SELECTIONS = {"stock": ("circus-omp", dict(select_within_bounds=False)),
              "gated": ("circus-omp", dict(select_within_bounds=True)),
              "gated_before": ("circus-omp-masked", dict(select_within_bounds=True))}


def one(run, w, tt, floors, seconds, offset, selections=("stock", "gated"), repeats=1):
    if "gated_before" in selections:
        import omp_masked

        omp_masked.register()
    cpj = json.load(open(f"{run}/carry_params.json"))
    inp = cpj["inputs"]
    params = cr.CarryParams(**{k: v for k, v in cpj["params"].items() if k in cr.CarryParams.__dataclass_fields__})
    drop = ast.literal_eval(inp["dropped_channels"]) if inp.get("dropped_channels") else []
    _, rec = cr._open(inp["binary"], np.load(inp["whitening"])["W"], drop)
    fs = rec.get_sampling_frequency()
    wf = int(params.window_s * fs)
    a = w * wf + int(offset * fs)
    b = a + int(seconds * fs)
    z = np.load(f"{run}/carry/bankin_w{w:02d}.npz")
    keep = z["group"] == tt - 1
    if not keep.any():
        return []
    bank = cr.Bank(z["ids"][keep], z["group"][keep], z["T"][keep])
    sigma = z["sigma"][keep]
    nch = int((np.asarray(rec.get_property("group")).astype(int) == tt - 1).sum())
    T = bank.T[:, :, :nch]
    tn = np.sqrt((T.astype(np.float64) ** 2).sum(axis=(1, 2)))
    x = cp.load_tetrode_traces(rec, tt - 1, a, b)
    noise, _ = cp.noise_mad_excised(x)
    win = rec.frame_slice(a, b)
    rows, ref = [], None
    for floor in floors:
        p = cr.CarryParams(**{**params.to_dict(), "match_snr_floor": floor})
        times, first = {sel: [] for sel in selections}, {}
        for rep in range(repeats):
            for sel in selections:
                method, kw = SELECTIONS[sel]
                node = PerGroupMatching(win, bank.templates(win, params.nbefore), method=method,
                                        amplitudes=cr.amplitude_bounds(bank, sigma, p), **kw)
                t0 = time.time()
                sp = run_node_pipeline(win, [node], {"n_jobs": 1, "chunk_duration": "1s", "progress_bar": False},
                                       job_name="match", squeeze_output=True, names=["spikes"])
                times[sel].append(time.time() - t0)
                node.clean()
                if rep == 0:
                    first[sel] = sp
        for sel in selections:
            sp, dt = first[sel], float(np.median(times[sel]))
            o = np.argsort(sp["sample_index"], kind="stable")
            fl = sp["sample_index"][o].astype(np.int64)
            lab = sp["cluster_index"][o].astype(np.int64)
            amp = cr.guard_amplitudes(sp["amplitude"][o].astype(np.float64), p)
            sc = cr.spike_scores(x, fl, lab, amp, T, noise, sigma, params.nbefore, params.nafter)
            reason, _ = cr.admit(fl + a, lab, amp, sc["snr"], sc["cos_pl"], len(T), params, fs=fs, a=a,
                                 n_frames=x.shape[0])
            acc = reason == 0
            row = dict(window=w, tetrode=f"TT{tt}", units=len(T), selection=sel, floor=floor, seconds=seconds,
                       match_s=dt, match_s_all=";".join(f"{t:.2f}" for t in times[sel]), fits=fl.size,
                       fits_mf45=int(np.sum(amp * tn[lab] / sigma[lab] >= 4.5)), accepted=int(acc.sum()))
            cur = (fl[acc], lab[acc], amp[acc])
            ref = cur if ref is None else ref
            i_r = pair(ref, cur, b - a + 10)
            i_c = pair(cur, ref, b - a + 10)
            ratio = cur[2][i_r[i_r >= 0]] / ref[2][i_r >= 0]
            row.update(acc_kept=float(np.mean(i_r >= 0)) if i_r.size else np.nan,
                       acc_new=float(np.mean(i_c < 0)) if i_c.size else np.nan,
                       **{f"amp_ratio_p{q}": float(np.percentile(ratio, q)) if ratio.size else np.nan
                          for q in (1, 50, 99)})
            rows.append(row)
    return rows


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("run")
    ap.add_argument("out")
    ap.add_argument("--windows", type=int, nargs="+", default=[5, 30])
    ap.add_argument("--tetrodes", type=int, nargs="+", default=[3, 4, 9, 10, 13])
    ap.add_argument("--floors", type=float, nargs="+", default=[2.5, 3.5, 4.0, 4.5])
    ap.add_argument("--seconds", type=float, default=60.0)
    ap.add_argument("--offset", type=float, default=600.0)
    ap.add_argument("--jobs", type=int, default=16)
    ap.add_argument("--selections", nargs="+", choices=list(SELECTIONS), default=["stock", "gated"])
    ap.add_argument("--repeats", type=int, default=1)
    args = ap.parse_args()
    out = Parallel(n_jobs=args.jobs)(delayed(one)(args.run, w, tt, args.floors, args.seconds, args.offset,
                                                  args.selections, args.repeats)
                                     for w in args.windows for tt in args.tetrodes)
    df = pd.DataFrame([r for o in out for r in o])
    df.to_csv(args.out, index=False)
    pd.set_option("display.width", 250)
    print(df.round(3).to_string(index=False))


if __name__ == "__main__":
    main()
