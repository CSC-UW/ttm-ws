"""Peel's noise fit on the pulse windows of a carry, by both of its estimators: which fits fail, and how far apart.

For each window with laser pulses and each of the given tetrodes, on the carry's whitened traces: the window fit
(60 pieces of 1 s spread over the window, as peel_pulses.py and pulse_hybrid.py make it) and the in-pulse fit (one
piece of 4,096 samples in each pulse from 15 ms after onset, spread_pieces, as pulse_hybrid.py makes it), each with
peelmatch's "yule-walker" estimator (its default up to 0.4.0, which since 0.4.0 raises when its filter is unstable)
and with Burg's method. One row per window, tetrode, fit and estimator: failed or not, the quiet share, the largest root of the
whitening filters and each wire's noise level.
~/projects/ttm-ws/.venv/bin/python noise_fit_census.py RUN OUT.csv [--tetrodes 4 6 9 10 11] [--jobs 8]
(PYTHONPATH must reach peelmatch 0.4.0 or later.)"""
import argparse
import ast
import json
import pathlib

import numpy as np
import pandas as pd
import peelmatch
from joblib import Parallel, delayed

from ttm import carry as cr

ROOT = pathlib.Path(__file__).resolve().parents[2]
PIECE, ONSET_MS = 4096, 15.0


def one(run, w, tetrodes):
    cpj = json.load(open(run / "carry_params.json"))
    inp = cpj["inputs"]
    params = cr.CarryParams(**{k: v for k, v in cpj["params"].items() if k in cr.CarryParams.__dataclass_fields__})
    drop = ast.literal_eval(inp["dropped_channels"]) if inp.get("dropped_channels") else []
    _, rec = cr._open(inp["binary"], np.load(inp["whitening"])["W"], drop)
    fs = rec.get_sampling_frequency()
    pulses = pathlib.Path(inp["pulses"])
    on, off = cr.read_pulses(pulses if pulses.is_absolute() else ROOT / pulses, fs)
    groups = np.asarray(rec.get_property("group")).astype(int)
    wf = int(params.window_s * fs)
    a, b = w * wf, min((w + 1) * wf, rec.get_num_frames())
    m = (on >= a) & (on < b)
    pon, poff = on[m], off[m]
    o15 = int(ONSET_MS * 1e-3 * fs)
    ranges = peelmatch.spread_pieces([(int(x0 + o15 - a), int(x1 - a)) for x0, x1 in zip(pon, poff)], len(pon), PIECE)
    rows = []
    for tt in tetrodes:
        ch = np.flatnonzero(groups == tt - 1)
        sub = rec.frame_slice(a, b).select_channels(np.asarray(rec.channel_ids)[ch])
        for fit, kw in (("window", dict(ar_pieces=60)), ("in-pulse", dict(ar_pieces=ranges))):
            for method in ("yule-walker", "burg"):
                row = dict(window=w, tetrode=f"TT{tt}", fit=fit, method=method, pulses=len(pon))
                try:
                    ar, lev, q = peelmatch.fit_noise(sub, ar_method=method, **kw)
                    row.update(failed=False, quiet=float(np.mean(q)),
                               max_root=float(max(np.abs(np.roots(np.r_[1.0, -x])).max() for x in ar)),
                               **{f"level{i + 1}": float(v) for i, v in enumerate(np.ravel(lev))})
                except ValueError:
                    row.update(failed=True)
                rows.append(row)
    return rows


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("run")
    ap.add_argument("out")
    ap.add_argument("--tetrodes", type=int, nargs="+", default=[4, 6, 9, 10, 11])
    ap.add_argument("--jobs", type=int, default=8)
    args = ap.parse_args()
    run = pathlib.Path(args.run)
    cpj = json.load(open(run / "carry_params.json"))
    inp = cpj["inputs"]
    params = cr.CarryParams(**{k: v for k, v in cpj["params"].items() if k in cr.CarryParams.__dataclass_fields__})
    rec = cr.open_sorting_recording(inp["binary"])
    fs = rec.get_sampling_frequency()
    pulses = pathlib.Path(inp["pulses"])
    on, _ = cr.read_pulses(pulses if pulses.is_absolute() else ROOT / pulses, fs)
    wf = int(params.window_s * fs)
    wins = sorted({int(t // wf) for t in on})
    print(f"peelmatch {peelmatch.__version__}; windows {wins}; tetrodes {args.tetrodes}")
    out = Parallel(n_jobs=args.jobs)(delayed(one)(run, w, args.tetrodes) for w in wins)
    df = pd.DataFrame([r for o in out for r in o])
    df.to_csv(args.out, index=False)
    print(df.groupby(["fit", "method"]).failed.agg(["sum", "size"]).to_string())


if __name__ == "__main__":
    main()
