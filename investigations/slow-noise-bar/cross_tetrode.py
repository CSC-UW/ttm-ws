"""Cross-tetrode coincidences of two runs' unit spikes by scored state, split into the spikes only
run A has, the spikes only run B has (no spike of the other run's units on the same tetrode within
MATCH samples) and run A's spikes that B shares.

Units flagged periodic (periodic_locks.csv) are left out of both runs. Deprivation is Wake inside
windows FIRST to LAST (1800 s windows); spontaneous wake is Wake outside them.

For each set and state, over all pairs of the given tetrodes:
- the cross-correlogram summed over pairs at lags up to 50 ms in 0.2 ms bins centred on zero,
  over the count chance predicts (n_i * n_j * bin / time in state), whose centre bin spans 0.2 ms;
- the Pearson r of counts in 20 ms and 100 ms bins, after each bout's mean count is subtracted,
  for bins inside bouts of 10 s or more, mean over pairs.

Usage: cross_tetrode.py RUN_A RUN_B HYPNOGRAM OUT_PREFIX [--tetrodes 4 ... 12] [--deprivation 48 57]
Writes OUT_PREFIX_ccg.csv (set, state, lag_ms, count, chance) and OUT_PREFIX_r.csv.
"""
import argparse
import itertools
import json
import pathlib

import numpy as np
import pandas as pd

FS = 30000.0
MATCH = 5
WIN_S = 1800.0
LAG_MS = 50.0
BIN_MS = 0.2
MIN_BOUT_S = 10.0


def load(run, tetrodes):
    s = np.load(run / "sorting" / "spikes.npy", mmap_mode="r")
    ids = np.array(json.loads((run / "sorting" / "numpysorting_info.json").read_text())["unit_ids"])
    group = np.load(run / "sorting" / "properties" / "group.npy")
    locks = pd.read_csv(run / "periodic_locks.csv").set_index("unit_id")["is_periodic"]
    periodic = np.array([bool(locks.get(int(u), False)) for u in ids])
    ui = np.asarray(s["unit_index"])
    t = np.asarray(s["sample_index"])
    out = {}
    for tt in tetrodes:
        keep = (group == tt - 1) & ~periodic
        out[tt] = np.sort(t[keep[ui]])
    return out


def matched(t, other):
    """Whether each of t has a spike of ``other`` within MATCH samples."""
    if other.size == 0:
        return np.zeros(t.size, bool)
    j = np.searchsorted(other, t)
    lo = np.abs(t - other[np.clip(j - 1, 0, other.size - 1)])
    hi = np.abs(other[np.clip(j, 0, other.size - 1)] - t)
    return np.minimum(lo, hi) <= MATCH


def ccg(a, b, edges):
    lag = int(np.ceil(edges[-1]))
    counts = np.zeros(edges.size - 1, np.int64)
    for c in range(0, a.size, 2_000_000):
        x = a[c:c + 2_000_000]
        lo = np.searchsorted(b, x - lag)
        hi = np.searchsorted(b, x + lag, side="right")
        n = hi - lo
        tot = int(n.sum())
        if tot == 0:
            continue
        rep = np.repeat(np.arange(x.size), n)
        k = np.arange(tot) - np.repeat(np.cumsum(n) - n, n) + lo[rep]
        counts += np.histogram(b[k] - x[rep], edges)[0]
    return counts


def bin_counts(t, bouts, width):
    """Counts in bins of ``width`` samples inside each bout, each bout's mean subtracted."""
    parts = []
    for st, en in bouts:
        nb = int((en - st) // width)
        if nb < 2:
            continue
        x = t[(t >= st) & (t < st + nb * width)]
        c = np.bincount(((x - st) // width).astype(np.int64), minlength=nb).astype(np.float64)
        parts.append(c - c.mean())
    return np.concatenate(parts) if parts else np.zeros(0)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("run_a", type=pathlib.Path)
    ap.add_argument("run_b", type=pathlib.Path)
    ap.add_argument("hypnogram")
    ap.add_argument("out")
    ap.add_argument("--tetrodes", type=int, nargs="+", default=list(range(4, 13)))
    ap.add_argument("--deprivation", type=int, nargs=2, default=[48, 57])
    args = ap.parse_args()

    A, B = load(args.run_a, args.tetrodes), load(args.run_b, args.tetrodes)
    sets = {"a": A, "b": B, "a_only": {}, "b_only": {}, "shared": {}}
    for tt in args.tetrodes:
        ma, mb = matched(A[tt], B[tt]), matched(B[tt], A[tt])
        sets["a_only"][tt], sets["shared"][tt], sets["b_only"][tt] = A[tt][~ma], A[tt][ma], B[tt][~mb]

    h = pd.read_csv(args.hypnogram)
    d0, d1 = args.deprivation[0] * WIN_S, (args.deprivation[1] + 1) * WIN_S
    states = {}
    for b in h.itertuples():
        st, en = max(b.start_s, 0.0), b.end_s
        if b.label == "Wake":
            for name, lo, hi in (("deprivation", d0, d1), ("spontaneous wake", -np.inf, d0), ("spontaneous wake", d1, np.inf)):
                s, e = max(st, lo), min(en, hi)
                if e > s:
                    states.setdefault(name, []).append((s, e))
        elif b.label in ("NREM", "REM"):
            states.setdefault(b.label, []).append((st, en))

    edges = (np.arange(-LAG_MS - BIN_MS / 2, LAG_MS + BIN_MS, BIN_MS)) * 1e-3 * FS
    centres = (edges[:-1] + edges[1:]) / 2 / FS * 1e3
    ccg_rows, r_rows = [], []
    for state, bouts in states.items():
        b = np.array(bouts) * FS
        dur = float((b[:, 1] - b[:, 0]).sum()) / FS
        long_bouts = b[(b[:, 1] - b[:, 0]) >= MIN_BOUT_S * FS]
        for name, S in sets.items():
            inside = {}
            for tt in args.tetrodes:
                t = S[tt]
                i = np.searchsorted(b[:, 0], t, side="right") - 1
                ok = (i >= 0) & (t < b[np.clip(i, 0, None), 1])
                inside[tt] = t[ok]
            total = np.zeros(centres.size, np.int64)
            chance = 0.0
            for ti, tj in itertools.combinations(args.tetrodes, 2):
                total += ccg(inside[ti], inside[tj], edges)
                chance += inside[ti].size * inside[tj].size * BIN_MS * 1e-3 / dur
            ccg_rows += [dict(set=name, state=state, lag_ms=round(float(c), 3), count=int(n), chance=chance)
                         for c, n in zip(centres, total)]
            for width_ms in (20, 100):
                X = {tt: bin_counts(inside[tt], long_bouts, width_ms * 1e-3 * FS) for tt in args.tetrodes}
                rs = [np.corrcoef(X[ti], X[tj])[0, 1] for ti, tj in itertools.combinations(args.tetrodes, 2)
                      if X[ti].std() > 0 and X[tj].std() > 0]
                r_rows.append(dict(set=name, state=state, bin_ms=width_ms, seconds=dur,
                                   spikes=int(sum(v.size for v in inside.values())),
                                   pairs=len(rs), mean_r=float(np.mean(rs)) if rs else np.nan))
            print(state, name, r_rows[-2]["spikes"], round(r_rows[-2]["mean_r"], 4), round(r_rows[-1]["mean_r"], 4),
                  flush=True)
    pd.DataFrame(ccg_rows).to_csv(f"{args.out}_ccg.csv", index=False)
    pd.DataFrame(r_rows).to_csv(f"{args.out}_r.csv", index=False)


if __name__ == "__main__":
    main()
