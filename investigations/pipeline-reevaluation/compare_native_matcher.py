"""runs_native_matcher.sh's carries against the t45s45 trial's carry (stock selection) on windows 0 to 23 of 48H.

Per run and window, from each ttm-sort.log (first line per window): accepted spikes, fits, matching and total time
(OUT_windows.csv). Per run, window and tetrode: accepted spikes of the trial (stock) and of the run (variant), the
run's accepted spikes the trial also accepts (same unit within 1 sample), and fits of each (OUT_tetrodes.csv).
The trial's carry ran beside other jobs, so its times compare only roughly with the three runs, which ran together.
~/projects/ttm-ws/.venv/bin/python compare_native_matcher.py OUT_PREFIX
"""
import re, sys, numpy as np, pandas as pd
from joblib import Parallel, delayed
S = "/nvme/neuropixels/tetrode_data/2026-10-20_09-02-12/sortings_carry/t45s45"
O = "/Volumes/scratch/gfindlay/ttm_pipeline_reeval/native_48h"
RUNS = {"stock": S, "gated": f"{O}/t45s45_cxg", "gated_ret": f"{O}/t45s45_cxg_ret", "gated_mf45_ret": f"{O}/t45s45_cxg_mf45_ret"}
def logrows(name, run):
    rows, seen = [], set()
    for line in open(f"{run}/ttm-sort.log"):
        m = re.search(r"w(\d+): ([\d,]+) accepted of ([\d,]+) fits.*match ([\d.]+) min, total ([\d.]+) min", line)
        if m and int(m.group(1)) < 24 and int(m.group(1)) not in seen:
            seen.add(int(m.group(1)))
            rows.append(dict(run=name, window=int(m.group(1)), accepted=int(m.group(2).replace(",", "")),
                             fits=int(m.group(3).replace(",", "")), match_min=float(m.group(4)), total_min=float(m.group(5))))
    return rows
L = pd.DataFrame([r for n, r in RUNS.items() for r in logrows(n, r)])
L.to_csv(sys.argv[1] + "_windows.csv", index=False)
P = L.pivot(index="window", columns="run", values=["accepted", "fits", "match_min"])
pd.set_option("display.width", 250); pd.set_option("display.max_rows", 100)
print(P.to_string())
print(L.groupby("run")[["accepted", "fits", "match_min", "total_min"]].sum().to_string())
BIG = np.int64(1) << 40
def tet(w):
    out = []
    zs = np.load(f"{S}/carry/spikes_w{w:02d}.npz"); bs = np.load(f"{S}/carry/bankin_w{w:02d}.npz")
    g = dict(zip(bs["ids"].astype(int), bs["group"].astype(int) + 1))
    ka = zs["reason"] == 0
    for name in ("gated", "gated_ret", "gated_mf45_ret"):
        z = np.load(f"{RUNS[name]}/carry/spikes_w{w:02d}.npz"); b = np.load(f"{RUNS[name]}/carry/bankin_w{w:02d}.npz")
        g2 = dict(g); g2.update(zip(b["ids"].astype(int), b["group"].astype(int) + 1))
        kb = z["reason"] == 0
        ks = np.sort(zs["unit"][ka] * BIG + zs["frame"][ka]); kq = z["unit"][kb] * BIG + z["frame"][kb]
        hit = np.zeros(kq.size, bool)
        for d in (0, -1, 1):
            i = np.clip(np.searchsorted(ks, kq + d), 0, ks.size - 1); hit |= ks[i] == kq + d
        ts = np.array([g[int(u)] for u in zs["unit"][ka]]); tq = np.array([g2.get(int(u), 0) for u in z["unit"][kb]])
        fs_ = np.array([g[int(u)] for u in zs["unit"]]); fq = np.array([g2.get(int(u), 0) for u in z["unit"]])
        for t in range(1, 17):
            out.append(dict(window=w, run=name, tetrode=t, stock=int((ts == t).sum()), variant=int((tq == t).sum()),
                            shared=int((hit & (tq == t)).sum()), fits_stock=int((fs_ == t).sum()), fits_variant=int((fq == t).sum())))
    return out
D = pd.DataFrame([r for rr in Parallel(n_jobs=12)(delayed(tet)(w) for w in range(24)) for r in rr])
D.to_csv(sys.argv[1] + "_tetrodes.csv", index=False)
T = D.groupby(["run", "tetrode"])[["stock", "variant", "shared", "fits_stock", "fits_variant"]].sum()
T["variant/stock"] = T.variant / T.stock; T["shared/stock"] = T.shared / T.stock; T["fits v/s"] = T.fits_variant / T.fits_stock
print(T.round(3).to_string())
