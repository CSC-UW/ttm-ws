"""Each donor's shape-floor rejection and median cosine in its home sort (window 48, the 24 h the hybrid
cut from) and in the hybrid's window 0 (h5_bp/cx, the hybrid unit with the most matches to its truth),
fits past the snr floor, snr 6 to 14.
~/projects/ttm-ws/.venv/bin/python shape_bias_home.py"""
import numpy as np, pandas as pd
O = "/Volumes/scratch/gfindlay/ttm_pipeline_reeval/hybrid"
HOME = {"TTM-003-48H": "/nvme/neuropixels/tetrode_data/2026-10-20_09-02-12/sortings_carry/main",
        "TTM-003-48H-2": "/nvme/neuropixels/tetrode_data/2026-11-03_09-01-38/sortings_carry/main"}
d = pd.read_csv("/Users/gfindlay@ad.wisc.edu/projects/ttm-ws/investigations/pipeline-reevaluation/hybrid/donors.csv")
zh = np.load(f"{O}/h5_bp/cx/carry/spikes_w00.npz")
def stats(snr, cos, m):
    m = m & np.isin(REASON, [0, 2]) & (snr >= 6) & (snr < 14) & np.isfinite(cos)
    return m.sum(), np.median(cos[m]) if m.any() else np.nan, np.mean(cos[m] < 0.5) if m.any() else np.nan
print(f"{'donor':6} {'home n':>8} {'home cos':>8} {'home <0.5':>9} | {'hyb n':>8} {'hyb cos':>7} {'hyb <0.5':>8}")
for _, r in d.iterrows():
    z = np.load(f"{HOME[r.session]}/carry/spikes_w48.npz"); REASON = z["reason"]
    a = stats(z["snr"], z["cos_pl"], z["unit"] == r.unit)
    t = np.sort(np.load(f"{O}/donors/{r['name']}.npz")["truth"]); t = t[t < 1800 * 30000]
    REASON = zh["reason"]
    acc = np.isin(zh["reason"], [0, 2])
    best, bu = -1, None
    for u in np.unique(zh["unit"]):
        f = zh["frame"][zh["unit"] == u]
        i = np.clip(np.searchsorted(t, f), 1, len(t) - 1)
        n = (np.minimum(np.abs(t[i] - f), np.abs(t[i - 1] - f)) <= 10).sum()
        if n > best: best, bu = n, u
    f = zh["frame"]; i = np.clip(np.searchsorted(t, f), 1, len(t) - 1)
    near = np.minimum(np.abs(t[i] - f), np.abs(t[i - 1] - f)) <= 10
    b = stats(zh["snr"], zh["cos_pl"], (zh["unit"] == bu) & near)
    print(f"{r['name']:6} {a[0]:>8,} {a[1]:>8.2f} {a[2]:>9.3f} | {b[0]:>8,} {b[1]:>7.2f} {b[2]:>8.3f}")
