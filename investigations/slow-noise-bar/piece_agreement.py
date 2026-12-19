"""Per piece: the fits and accepted fits of surrogate_fits.py on the native traces at the run's floor,
beside those the run saved for the same units (matched, on the given tetrodes) in the same span.

Usage: piece_agreement.py RUN PIECES.csv SURROGATES.csv OUT.csv [--tetrodes 4 ... 12] [--seconds 60]
"""
import argparse
import json
import pathlib

import numpy as np
import pandas as pd

ap = argparse.ArgumentParser()
ap.add_argument("run", type=pathlib.Path)
ap.add_argument("pieces")
ap.add_argument("surrogates")
ap.add_argument("out")
ap.add_argument("--tetrodes", type=int, nargs="+", default=list(range(4, 13)))
ap.add_argument("--seconds", type=float, default=60.0)
a = ap.parse_args()
params = json.loads((a.run / "carry_params.json").read_text())["params"]
fs = 30000.0
r = pd.read_csv(a.surrogates)
r = r[(r.trace == "native") & (r.bar == "main")]
rows = []
for p in pd.read_csv(a.pieces).itertuples():
    w = int(p.window)
    s0 = int(w * params["window_s"] * fs) + int(round(p.offset_s * fs))
    s1 = s0 + int(a.seconds * fs)
    zb = np.load(a.run / "carry" / f"bankin_w{w:02d}.npz")
    z = np.load(a.run / "carry" / f"spikes_w{w:02d}.npz")
    units = zb["ids"][zb["matched"] & np.isin(zb["group"], [t - 1 for t in a.tetrodes])]
    m = (z["frame"] >= s0) & (z["frame"] < s1) & np.isin(z["unit"], units)
    q = r[r.window == w]
    rows.append(dict(window=w, saved_fits=int(m.sum()), piece_fits=int(q.fits.sum()),
                     saved_accepted=int((m & (z["reason"] == 0)).sum()), piece_accepted=int(q.accepted.sum())))
out = pd.DataFrame(rows)
out.to_csv(a.out, index=False)
print(out.to_string(index=False))
