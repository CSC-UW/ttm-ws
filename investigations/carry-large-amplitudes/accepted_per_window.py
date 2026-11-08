"""Accepted fits per unit and window of both carry runs (reason 0 in spikes_wNN.npz), with the unit's tetrode
(1-based) from the window's bank, and the norm of the unit's template in that bank.

Argument: output CSV."""
import glob
import sys

import numpy as np
import pandas as pd

TD = "/nvme/neuropixels/tetrode_data"
S = {"TTM-003-48H": "2026-10-20_09-02-12", "TTM-003-48H-2": "2026-11-03_09-01-38"}
rows = []
for exp, ses in S.items():
    run = f"{TD}/{ses}/sortings_carry/main"
    for f in sorted(glob.glob(f"{run}/carry/spikes_w*.npz")):
        w = int(f[-6:-4])
        z = np.load(f)
        unit, reason = z["unit"], z["reason"]
        b = np.load(f"{run}/carry/bankin_w{w:02d}.npz")
        ids, grp, T = b["ids"], b["group"], b["T"].astype(np.float64)
        n = pd.Series(unit[reason == 0]).value_counts()
        for k, u in enumerate(ids):
            rows.append({"exp": exp, "w": w, "unit": int(u), "tetrode": int(grp[k]) + 1,
                         "accepted": int(n.get(u, 0)), "template_norm": float(np.sqrt((T[k] ** 2).sum()))})
pd.DataFrame(rows).to_csv(sys.argv[1], index=False, float_format="%.4g")
