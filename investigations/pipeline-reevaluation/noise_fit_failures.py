"""Whether any of the carries that matched with peel met a failed noise fit.

Those carries (peel_matcher.py, peel from the design folder) fitted each tetrode's noise on the first 60 s of each
window with peel's default estimator, which up to peelmatch 0.3.0 returned a failed fit without warning (a noise
level near 0 floods the matcher; see noise_fit_census.py). For each distinct binary and whitening among the given
runs, every window and every tetrode: that fit with peelmatch 0.4.0's default estimator, which raises when its
filter is unstable, and with Burg's method for comparison. One row per binary, window, tetrode and estimator:
failed or not, the largest root of the whitening filters, the quiet share and each wire's noise level.
~/projects/ttm-ws/.venv/bin/python noise_fit_failures.py OUT.csv RUN [RUN ...] [--jobs 16]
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

FIRST_S = 60.0


def source(run):
    cpj = json.load(open(pathlib.Path(run) / "carry_params.json"))
    inp = cpj["inputs"]
    params = cr.CarryParams(**{k: v for k, v in cpj["params"].items() if k in cr.CarryParams.__dataclass_fields__})
    drop = ast.literal_eval(inp["dropped_channels"]) if inp.get("dropped_channels") else []
    return inp["binary"], inp["whitening"], tuple(drop), params.window_s


def one(binary, whitening, drop, window_s, w):
    _, rec = cr._open(binary, np.load(whitening)["W"], list(drop))
    fs = rec.get_sampling_frequency()
    groups = np.asarray(rec.get_property("group")).astype(int)
    wf = int(window_s * fs)
    a = w * wf
    b = min(a + int(FIRST_S * fs), (w + 1) * wf, rec.get_num_frames())
    rows = []
    for g in sorted(set(groups.tolist())):
        sub = rec.frame_slice(a, b).select_channels(np.asarray(rec.channel_ids)[groups == g])
        for method in ("yule-walker", "burg"):
            row = dict(binary=binary, whitening=whitening, window=w, tetrode=f"TT{g + 1}", method=method,
                       seconds=(b - a) / fs)
            try:
                ar, lev, q = peelmatch.fit_noise(sub, ar_seconds=FIRST_S, ar_pieces=1, ar_method=method)
                row.update(failed=False, quiet=float(np.mean(q)),
                           max_root=float(max(np.abs(np.roots(np.r_[1.0, -x])).max() for x in ar)),
                           **{f"level{i + 1}": float(v) for i, v in enumerate(np.ravel(lev))})
            except ValueError:
                row.update(failed=True)
            rows.append(row)
    return rows


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("out")
    ap.add_argument("runs", nargs="+")
    ap.add_argument("--jobs", type=int, default=16)
    args = ap.parse_args()
    srcs = sorted({source(r) for r in args.runs})
    tasks = []
    for binary, whitening, drop, window_s in srcs:
        n = cr.open_sorting_recording(binary).get_num_frames()
        fs = cr.open_sorting_recording(binary).get_sampling_frequency()
        nw = int(np.ceil(n / int(window_s * fs)))
        print(f"{binary} ({whitening}): {nw} windows")
        tasks += [(binary, whitening, drop, window_s, w) for w in range(nw)]
    print(f"peelmatch {peelmatch.__version__}; {len(srcs)} sources, {len(tasks)} windows")
    out = Parallel(n_jobs=args.jobs)(delayed(one)(*t) for t in tasks)
    df = pd.DataFrame([r for o in out for r in o])
    df.to_csv(args.out, index=False)
    print(df.groupby(["binary", "method"]).failed.agg(["sum", "size"]).to_string())
    print(df[df.failed][["binary", "window", "tetrode", "method"]].to_string())


if __name__ == "__main__":
    main()
