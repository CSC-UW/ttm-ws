"""Rules that stop matching a carry unit which accepts almost nothing, replayed on a finished or running carry.

Per window and unit of the carry (spikes_wNN.npz, units of bankin_wNN.npz): fits and accepted spikes. A rule retires
a unit after K windows in a row in which it was matched and accepted under N spikes; a retired unit is not matched
until a probe window (every M windows, from window 0; none if M is 0), where it is matched again and stays if it
accepts N or more. Replayed on the counts as they are, so the fits of the other units are taken as unchanged when a
unit is not matched (an approximation; a carry with the rule measures it). Per run and rule: the share of fits in
windows where a unit is retired ("fits_saved") and of accepted spikes there ("accepted_lost"), units ever retired,
and the most any unit loses of its accepted spikes.
~/projects/ttm-ws/.venv/bin/python retire_replay.py OUT_PREFIX RUN [RUN ...] [--jobs 16]
Writes OUT_PREFIX_counts.csv (run, window, unit, tetrode, fits, accepted), OUT_PREFIX_rules.csv and
OUT_PREFIX_units.csv (per run, rule and unit retired at least once: windows retired, accepted lost)."""
import argparse
import glob
import itertools
import pathlib

import numpy as np
import pandas as pd
from joblib import Parallel, delayed

RULES = [dict(N=n, K=k, M=m) for n, k, m in itertools.product((10, 30, 100), (1, 2, 3), (0, 6, 12))]


def count(run, w):
    z = np.load(f"{run}/carry/spikes_w{w:02d}.npz")
    b = np.load(f"{run}/carry/bankin_w{w:02d}.npz")
    u, acc = z["unit"].astype(np.int64), z["reason"] == 0
    ids = b["ids"].astype(np.int64)
    srt = np.sort(ids)
    o = np.searchsorted(srt, u)
    if not np.all(srt[np.clip(o, 0, srt.size - 1)] == u):
        raise ValueError(f"{run} w{w}: spikes of units not in bankin")
    k = np.searchsorted(srt, ids)
    fits = np.bincount(o, minlength=ids.size)[k]
    accepted = np.bincount(o, weights=acc, minlength=ids.size)[k].astype(np.int64)
    return pd.DataFrame(dict(run=pathlib.Path(run).name, window=w, unit=ids, tetrode=b["group"].astype(int) + 1,
                             fits=fits, accepted=accepted))


def replay(df, N, K, M):
    saved = lost = 0
    rows = []
    for u, d in df.groupby("unit"):
        d = d.sort_values("window")
        retired, run_low, n_ret, u_lost = False, 0, 0, 0
        for w, f, a in zip(d["window"], d["fits"], d["accepted"]):
            if retired and not (M and w % M == 0):
                saved += f
                lost += a
                u_lost += a
                n_ret += 1
                continue
            low = a < N
            if retired:
                retired = low
                run_low = K if low else 0
                continue
            run_low = run_low + 1 if low else 0
            retired = run_low >= K
        if n_ret:
            rows.append(dict(unit=u, tetrode=int(d["tetrode"].iloc[0]), windows_retired=n_ret,
                             accepted=int(d["accepted"].sum()), accepted_lost=int(u_lost)))
    return saved, lost, rows


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("out_prefix")
    ap.add_argument("runs", nargs="+")
    ap.add_argument("--jobs", type=int, default=16)
    args = ap.parse_args()
    parts = []
    for run in args.runs:
        ws = sorted(int(pathlib.Path(f).stem[8:]) for f in glob.glob(f"{run}/carry/bankin_w*.npz"))
        ws = [w for w in ws if pathlib.Path(f"{run}/carry/spikes_w{w:02d}.npz").exists()]
        parts += Parallel(n_jobs=args.jobs)(delayed(count)(run, w) for w in ws)
    C = pd.concat(parts, ignore_index=True)
    C.to_csv(f"{args.out_prefix}_counts.csv", index=False)
    rows_r, rows_u = [], []
    for run, df in C.groupby("run"):
        tf, ta = df["fits"].sum(), df["accepted"].sum()
        for rule in RULES:
            s, lo, ur = replay(df, **rule)
            lost_share = [r["accepted_lost"] / max(r["accepted"], 1) for r in ur]
            rows_r.append(dict(run=run, windows=df["window"].nunique(), **rule, fits_saved=s / tf,
                               accepted_lost=lo / ta, units_retired=len(ur),
                               max_unit_lost=max(lost_share) if ur else 0.0,
                               units_lost_over_1pct=int(np.sum(np.array(lost_share) > 0.01))))
            rows_u += [dict(run=run, **rule, **r) for r in ur]
    Rr = pd.DataFrame(rows_r)
    Rr.to_csv(f"{args.out_prefix}_rules.csv", index=False)
    pd.DataFrame(rows_u).to_csv(f"{args.out_prefix}_units.csv", index=False)
    pd.set_option("display.width", 250)
    pd.set_option("display.max_rows", 500)
    print(Rr.round(4).to_string(index=False))


if __name__ == "__main__":
    main()
