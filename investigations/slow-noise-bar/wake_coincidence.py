"""Cross-tetrode correlation, in wake pieces, of the fits a raised or lowered noise bar adds, on the
native traces and on the traces times -1, against the same for two runs' unit spikes.

From surrogate_fits.py --times: per piece, trace (native, negated) and tetrode, the fits accepted at
the run's bar ("main"), at the table's bar ("table"), and the table's fits with no accepted fit of
the run's bar on the same tetrode within MATCH samples ("added"). From the runs' sortings (RUN_A is
the carry with the table, RUN_B the run the fits come from): RUN_A's spikes, RUN_B's, and RUN_A's with
no RUN_B spike on the same tetrode within MATCH samples ("a_only"). Units flagged periodic in RUN_B (surrogate fits)
or in their own run (sortings) are left out.

Per set, kind and bin width (20 and 100 ms): each tetrode's counts per bin over each piece, the
piece's mean subtracted, the pieces of a kind joined; the Pearson r of each pair of tetrodes and the
mean over pairs; and the set's events per tetrode-second.

Usage: wake_coincidence.py PIECES.csv TIMES.npz RUN_A RUN_B OUT.csv [--tetrodes 4 ... 12]
"""
import argparse
import itertools
import pathlib

import numpy as np
import pandas as pd

from cross_tetrode import FS, MATCH, load, matched


def periodic_units(run):
    locks = pd.read_csv(run / "periodic_locks.csv")
    return set(locks.unit_id[locks.is_periodic.astype(bool)].astype(int))


def binned(frames, start, n_frames, width):
    nb = int(n_frames // width)
    x = frames[(frames >= start) & (frames < start + nb * width)]
    c = np.bincount(((x - start) // width).astype(np.int64), minlength=nb).astype(np.float64)
    return c - c.mean()


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("pieces")
    ap.add_argument("times")
    ap.add_argument("run_a", type=pathlib.Path)
    ap.add_argument("run_b", type=pathlib.Path)
    ap.add_argument("out")
    ap.add_argument("--tetrodes", type=int, nargs="+", default=list(range(4, 13)))
    args = ap.parse_args()

    pieces = pd.read_csv(args.pieces)
    z = np.load(args.times)
    drop = periodic_units(args.run_b)
    keep = ~np.isin(z["unit"], list(drop))
    fits = pd.DataFrame({c: z[c][keep] for c in ("window", "tetrode", "trace", "bar", "frame")})
    A, B = load(args.run_a, args.tetrodes), load(args.run_b, args.tetrodes)

    sets = {}
    for pc in pieces.itertuples():
        w, start = int(pc.window), int(round(pc.start_s * FS))
        n = int(round((pc.end_s - pc.start_s) * FS))
        f = fits[fits.window == w]
        for tt in args.tetrodes:
            for trace in ("native", "negated"):
                g = f[(f.tetrode == tt) & (f.trace == trace)]
                m = np.sort(g.frame[g.bar == "main"].to_numpy())
                t = np.sort(g.frame[g.bar == "table"].to_numpy())
                for name, x in ((f"{trace} main", m), (f"{trace} table", t), (f"{trace} added", t[~matched(t, m)])):
                    sets.setdefault((pc.kind, name), {}).setdefault(tt, []).append((x, start, n))
            a = A[tt][(A[tt] >= start) & (A[tt] < start + n)]
            b = B[tt][(B[tt] >= start) & (B[tt] < start + n)]
            for name, x in (("run a", a), ("run b", b), ("run a_only", a[~matched(a, b)])):
                sets.setdefault((pc.kind, name), {}).setdefault(tt, []).append((x, start, n))

    rows = []
    for (kind, name), per_tt in sets.items():
        seconds = sum(n for _, _, n in per_tt[args.tetrodes[0]]) / FS
        events = sum(x.size for parts in per_tt.values() for x, _, _ in parts)
        for width_ms in (20, 100):
            width = width_ms * 1e-3 * FS
            X = {tt: np.concatenate([binned(x, s, n, width) for x, s, n in parts]) for tt, parts in per_tt.items()}
            rs = [np.corrcoef(X[i], X[j])[0, 1] for i, j in itertools.combinations(args.tetrodes, 2)
                  if X[i].std() > 0 and X[j].std() > 0]
            rows.append(dict(kind=kind, set=name, bin_ms=width_ms, pieces=len(per_tt[args.tetrodes[0]]),
                             per_tetrode_s=events / (seconds * len(args.tetrodes)), pairs=len(rs),
                             mean_r=float(np.mean(rs)) if rs else np.nan,
                             sem_r=float(np.std(rs, ddof=1) / np.sqrt(len(rs))) if len(rs) > 1 else np.nan))
    out = pd.DataFrame(rows).sort_values(["kind", "bin_ms", "set"])
    out.to_csv(args.out, index=False)
    print(out.round(4).to_string(index=False))


if __name__ == "__main__":
    main()
