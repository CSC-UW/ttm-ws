"""One unit's template in two carry runs of a session, window by window, and quality metrics of chosen units.

Per window given: the max-shift cosine (shifts up to 10 samples) between the two runs' templates of the
unit, and in each run between the unit and every other unit of its tetrode, from carry/bank_wNN.npz.
Then the quality metrics of the chosen units from each run's analyzer.zarr.

Arguments: session folder name, run A, run B, unit, comma-separated units for the metrics, output prefix,
then windows. Writes <prefix>_cos.csv and <prefix>_metrics.csv."""
import sys

import numpy as np
import pandas as pd
import spikeinterface as si

SESSION, RA, RB, UNIT, QU, OUT = sys.argv[1:7]
UNIT, QU = int(UNIT), QU.split(",")
WINS = [int(w) for w in sys.argv[7:]]
B = f"/nvme/neuropixels/tetrode_data/{SESSION}/sortings_carry"
METRICS = ["num_spikes", "snr", "isi_violations_ratio", "rp_contamination", "sd_ratio", "isolation_distance",
           "l_ratio", "presence_ratio", "silhouette"]


def cos_maxshift(a, b, maxs=10):
    best = -1.0
    for s in range(-maxs, maxs + 1):
        x, y = (a[s:], b[:a.shape[0] - s]) if s >= 0 else (a[:s], b[-s:])
        best = max(best, float((x * y).sum() / np.sqrt((x * x).sum() * (y * y).sum())))
    return best


rows = []
for w in WINS:
    bank = {r: np.load(f"{B}/{r}/carry/bank_w{w:02d}.npz") for r in (RA, RB)}
    k = {r: bank[r]["ids"].tolist().index(UNIT) for r in (RA, RB)}
    rows.append({"w": w, "run": "between", "other": UNIT,
                 "cos": cos_maxshift(bank[RA]["T"][k[RA]], bank[RB]["T"][k[RB]])})
    for r in (RA, RB):
        ids, g, T = bank[r]["ids"].tolist(), bank[r]["group"], bank[r]["T"]
        for i, u in enumerate(ids):
            if g[i] == g[k[r]] and u != UNIT:
                rows.append({"w": w, "run": r, "other": u, "cos": cos_maxshift(T[k[r]], T[i])})
pd.DataFrame(rows).to_csv(f"{OUT}_cos.csv", index=False, float_format="%.4f")

out = []
for r in (RA, RB):
    an = si.load_sorting_analyzer(f"{B}/{r}/analyzer.zarr", load_extensions=False)
    q = an.load_extension("quality_metrics").get_data()
    q.index = q.index.astype(str)
    out.append(q.loc[[u for u in QU if u in q.index], [c for c in METRICS if c in q.columns]].assign(run=r))
pd.concat(out).rename_axis("unit").reset_index().to_csv(f"{OUT}_metrics.csv", index=False, float_format="%.4f")
print(pd.read_csv(f"{OUT}_cos.csv").pivot_table(index=["run", "other"], columns="w", values="cos").round(3))
print(pd.read_csv(f"{OUT}_metrics.csv").round(3).to_string(index=False))
