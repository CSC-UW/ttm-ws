"""How much each tetrode's background inside TTM-003-48H's laser pulses spreads a planted cell's evidence: for units 16
and 7, the reference R of each pulse window (pulse_shapes.py, unit_window_means.npz, noise units) projected on
random stretches (-30 to +60 samples) of each tetrode's whitened traces in noise units, from 15 ms after onset to
offset and in control spans as long from 500 ms after onset, as R's least-squares scale; the variance and 99th
percentile of that scale per tetrode, median over windows. Tetrodes: TT4, TT6, TT9, TT11 (the donors' own and the
hosts of pulse_hybrid.py).
NUMBA_CACHE_DIR=... ~/projects/ttm-ws/.venv/bin/python pulse_background.py RUN_DIR SHAPES_BULK OUT_CSV"""
import ast
import json
import pathlib
import sys

sys.dont_write_bytecode = True

import numpy as np
import pandas as pd
from joblib import Parallel, delayed

from ttm import capture as cp
from ttm import carry as cr

ROOT = pathlib.Path(__file__).resolve().parents[2]
UNITS, GROUPS, N_STRETCH = (16, 7), (3, 5, 8, 10), 20_000


def job(run, inp, w, R, on, off, seed=0):
    drop = ast.literal_eval(inp["dropped_channels"]) if inp.get("dropped_channels") else []
    _, rec = cr._open(inp["binary"], np.load(inp["whitening"])["W"], drop)
    fs = rec.get_sampling_frequency()
    wf = int(1800 * fs)
    a = w * wf
    m = (on >= a) & (on < a + wf)
    pon, poff = on[m], off[m]
    s0, s1 = int(pon[0] - 2 * fs), int(poff[-1] + 2 * fs)
    X = rec.get_traces(start_frame=s0, end_frame=s1).astype(np.float32)
    groups = np.asarray(rec.get_property("group")).astype(int)
    rng = np.random.default_rng(seed + w)
    cand = np.sort(rng.integers(s0 + 40, s1 - 70, 100_000))
    o15, c0 = int(0.015 * fs), int(0.5 * fs)
    spans = {"pulse 15 ms-offset": cr.in_intervals(cand, pon + o15, poff),
             "control": cr.in_intervals(cand, pon + c0, pon + c0 + (poff - pon - o15))}
    out = []
    for u in UNITS:
        if (u, w) not in R:
            continue
        r = R[(u, w)]
        for g in GROUPS:
            ch = np.flatnonzero(groups == g)
            if len(ch) != r.shape[1]:
                continue
            x = X[:, ch]
            x = x / cp.noise_mad_excised(x)[0]
            for name, msk in spans.items():
                S = cp.snippets(x, cand[msk][:N_STRETCH] - s0, nbefore=30, nafter=60)
                sc = np.einsum("ntc,tc->n", S, r) / (r ** 2).sum()
                out.append(dict(unit=u, window=w, tetrode=f"TT{g + 1}", span=name, var=float(np.var(sc)),
                                p99=float(np.quantile(sc, 0.99))))
    return out


def main():
    run, bulk, out_csv = pathlib.Path(sys.argv[1]), pathlib.Path(sys.argv[2]), sys.argv[3]
    inp = json.load(open(run / "carry_params.json"))["inputs"]
    z = np.load(bulk / "unit_window_means.npz")
    R = {(int(k.split("|")[0][1:]), int(k.split("|")[1][1:])): z[k] for k in z.files if k.endswith("|R")}
    pulses = pathlib.Path(inp["pulses"])
    on, off = cr.read_pulses(pulses if pulses.is_absolute() else ROOT / pulses, 30000.0)
    wins = sorted(set((on // int(1800 * 30000)).tolist()))
    rows = [r for o in Parallel(n_jobs=12)(delayed(job)(run, inp, w, R, on, off) for w in wins) for r in o]
    d = pd.DataFrame(rows).groupby(["unit", "tetrode", "span"], as_index=False)[["var", "p99"]].median()
    d.to_csv(out_csv, index=False)
    print(d.round(4).to_string())


if __name__ == "__main__":
    main()
