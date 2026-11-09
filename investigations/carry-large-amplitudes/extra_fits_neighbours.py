"""Fits of each run within 89 samples of run B's accepted fits (extra_fits.py's tables), leaving out each run's
fits of the same unit within 9 samples: per window, class (B-only or shared) and run.

Arguments: session folder name, run A, run B, scratch folder of extra_fits.py, output CSV, then the windows."""
import glob
import sys

import numpy as np
import pandas as pd

SESSION, RA, RB, SC, OUT = sys.argv[1:6]
WINDOWS = [int(w) for w in sys.argv[6:]]
B = f"/nvme/neuropixels/tetrode_data/{SESSION}/sortings_carry"
rows = []
for w in WINDOWS:
    sp = {r: np.load(f"{B}/{r}/carry/spikes_w{w:02d}.npz") for r in (RA, RB)}
    bk = {r: np.load(f"{B}/{r}/carry/bankin_w{w:02d}.npz") for r in (RA, RB)}
    for f in sorted(glob.glob(f"{SC}/extra_fits_w{w:02d}_TT*.parquet")):
        t = pd.read_parquet(f)
        t = t[t.run == RB]
        g = int(t.tetrode.iloc[0]) - 1
        for r in (RA, RB):
            ids = bk[r]["ids"][bk[r]["group"] == g]
            m = np.isin(sp[r]["unit"], ids)
            fr, un = sp[r]["frame"][m], sp[r]["unit"][m]
            o = np.argsort(fr, kind="stable")
            fr, un = fr[o], un[o]
            for kind, sel in (("B_only", ~t.shared.to_numpy()), ("shared", t.shared.to_numpy())):
                q, qu = t.frame.to_numpy()[sel], t.unit.to_numpy()[sel]
                lo, hi = np.searchsorted(fr, q - 89), np.searchsorted(fr, q + 89, side="right")
                n = np.array([((np.abs(fr[a:b] - x) > 9) | (un[a:b] != u)).sum() for a, b, x, u in zip(lo, hi, q, qu)])
                rows.append({"w": w, "tetrode": g + 1, "class": kind, "run": r, "fits": q.size, "neighbours": n.sum()})
d = pd.DataFrame(rows).groupby(["w", "class", "run"])[["fits", "neighbours"]].sum().reset_index()
d["neighbours_per_fit"] = d.neighbours / d.fits
d.to_csv(OUT, index=False, float_format="%.3f")
print(d.to_string())
