"""Where two carry runs of one session differ in their accepted fits: position in the matching chunk,
inter-spike intervals and admission decisions.

Per run and window: accepted fits and all fits in each tenth of the 1 s chunks the carry matches in
(counted from the window's first sample), and the fits per admission reason. From each run's exported
sorting, for the seed units (ids under 2000) on TT4 to TT12: a histogram of the intervals between
consecutive spikes, and the spike count.

Arguments: session folder name, run A, run B, output folder, file prefix. Writes <prefix>_chunk.csv,
<prefix>_reasons.csv and <prefix>_isi.csv."""
import pathlib
import sys

import numpy as np
import pandas as pd
import spikeinterface.full as si
from joblib import Parallel, delayed

B = f"/nvme/neuropixels/tetrode_data/{sys.argv[1]}/sortings_carry"
RUNS = (sys.argv[2], sys.argv[3])
OUT, PRE = sys.argv[4], sys.argv[5]
FS = 30000
EDGES = np.array([45, 52, 60, 75, 90, 120, 150, 210, 300, 450, 600, 900, 1500, 3000])
NW = len(list(pathlib.Path(f"{B}/{RUNS[0]}/carry").glob("spikes_w*.npz")))


def window(run, w):
    z = np.load(f"{B}/{run}/carry/spikes_w{w:02d}.npz")
    tenth = (z["frame"] % FS) * 10 // FS
    acc = z["reason"] == 0
    chunk = pd.DataFrame({"run": run, "w": w, "tenth": np.arange(10),
                          "accepted": np.bincount(tenth[acc], minlength=10),
                          "fits": np.bincount(tenth, minlength=10)})
    reasons = pd.DataFrame({"run": run, "w": w, "reason": np.arange(6),
                            "fits": np.bincount(z["reason"], minlength=6)})
    return chunk, reasons


res = Parallel(n_jobs=16)(delayed(window)(r, w) for r in RUNS for w in range(NW))
pd.concat([c for c, _ in res]).to_csv(f"{OUT}/{PRE}_chunk.csv", index=False)
pd.concat([r for _, r in res]).to_csv(f"{OUT}/{PRE}_reasons.csv", index=False)

b0 = np.load(f"{B}/{RUNS[0]}/carry/bankin_w00.npz")
seeds = [int(u) for u, g in zip(b0["ids"], b0["group"]) if u < 2000 and 3 <= g <= 11]
rows = []
for r in RUNS:
    s = si.load(f"{B}/{r}/sorting")
    h = np.zeros(EDGES.size - 1, np.int64)
    n = 0
    for u in seeds:
        t = s.get_unit_spike_train(u).astype(np.int64)
        h += np.histogram(np.diff(t), EDGES)[0]
        n += t.size
    rows += [{"run": r, "lo_ms": EDGES[i] / 30.0, "hi_ms": EDGES[i + 1] / 30.0, "intervals": int(h[i]), "spikes": n}
             for i in range(h.size)]
pd.DataFrame(rows).to_csv(f"{OUT}/{PRE}_isi.csv", index=False, float_format="%.3f")
print("seed units", seeds)
