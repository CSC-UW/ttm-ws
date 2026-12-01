"""Which of peel's two noise estimators fits held-out noise better, on pieces spread over a window.

For each given window and tetrode, on a carry's whitened traces: both estimators fitted on 60 pieces of 1 s spread
over the window (the fit signed off for a peel carry), then tested on the same pieces moved 15 s later (half the
spacing between pieces, so none overlaps a fitted one). In the quiet windows of 64 samples of the held-out pieces
(chosen as the fit chooses them), each wire's filter predicts samples 12 to 63 from the 12 before; "left" is the mean
squared error, "stated" the fit's squared noise level. One row per window, tetrode, wire and estimator.
~/projects/ttm-ws/.venv/bin/python noise_fit_heldout.py RUN OUT.csv [--tetrodes 4 8 9 12] [--windows 0 3 8 11]
(PYTHONPATH must reach peelmatch 0.4.0 or later.)"""
import argparse
import ast
import json

import numpy as np
import pandas as pd
import peelmatch
from peelmatch import matching as pm

from ttm import carry as cr

ORDER, PIECES, SHIFT_S = 12, 60, 15.0


def left(wq, a):
    e = wq[:, ORDER:].copy()
    for k in range(1, ORDER + 1):
        e -= a[k - 1] * wq[:, ORDER - k: wq.shape[1] - k]
    return float(np.mean(e * e))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("run")
    ap.add_argument("out")
    ap.add_argument("--tetrodes", type=int, nargs="+", default=[4, 8, 9, 12])
    ap.add_argument("--windows", type=int, nargs="+", default=[0, 3, 8, 11])
    args = ap.parse_args()
    cpj = json.load(open(f"{args.run}/carry_params.json"))
    inp = cpj["inputs"]
    params = cr.CarryParams(**{k: v for k, v in cpj["params"].items() if k in cr.CarryParams.__dataclass_fields__})
    drop = ast.literal_eval(inp["dropped_channels"]) if inp.get("dropped_channels") else []
    _, rec = cr._open(inp["binary"], np.load(inp["whitening"])["W"], drop)
    fs = rec.get_sampling_frequency()
    groups = np.asarray(rec.get_property("group")).astype(int)
    wf = int(params.window_s * fs)
    rows = []
    for w in args.windows:
        for tt in args.tetrodes:
            sub = rec.frame_slice(w * wf, min((w + 1) * wf, rec.get_num_frames())).select_channels(
                np.asarray(rec.channel_ids)[groups == tt - 1])
            held = pm._noise_pieces(sub, 60.0, PIECES) + int(SHIFT_S * fs)
            held = held[held[:, 1] <= sub.get_num_frames()]
            wq, quiet = pm._quiet_windows(np.concatenate([sub.get_traces(start_frame=s, end_frame=e) for s, e in held]))
            for method in ("yule-walker", "burg"):
                ar, lev, _ = peelmatch.fit_noise(sub, ar_order=ORDER, ar_pieces=PIECES, ar_method=method)
                for c in range(len(lev)):
                    rows.append(dict(window=w, tetrode=f"TT{tt}", wire=c + 1, method=method, held_quiet=quiet,
                                     stated=float(lev[c] ** 2), left=left(wq[:, :, c], ar[c])))
    df = pd.DataFrame(rows)
    df.to_csv(args.out, index=False)
    p = df.pivot_table(index=["window", "tetrode", "wire"], columns="method", values=["stated", "left"])
    s = pd.DataFrame({"left burg/yw": p[("left", "burg")] / p[("left", "yule-walker")],
                      "stated/left yw": p[("stated", "yule-walker")] / p[("left", "yule-walker")],
                      "stated/left burg": p[("stated", "burg")] / p[("left", "burg")]})
    print(s.groupby("tetrode").agg(["min", "median", "max"]).round(3).to_string())


if __name__ == "__main__":
    main()
