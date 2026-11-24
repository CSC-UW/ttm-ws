"""Residual energy per value (noise units, the carry's resid score) of fits with snr 6 to 14 past the snr floor,
window 0: hybrid fits at a planted spike, per target group, against SD1 without donors on the same group.
~/projects/ttm-ws/.venv/bin/python shape_bias_resid.py"""
import numpy as np, pandas as pd
O = "/Volumes/scratch/gfindlay/ttm_pipeline_reeval/hybrid"
d = pd.read_csv("/Users/gfindlay@ad.wisc.edu/projects/ttm-ws/investigations/pipeline-reevaluation/hybrid/donors.csv")
def load(run):
    z = np.load(f"{run}/carry/spikes_w00.npz"); bk = np.load(f"{run}/carry/bankin_w00.npz")
    gmap = dict(zip(bk["ids"].tolist(), bk["group"].tolist()))
    g = np.array([gmap[u] for u in z["unit"]])
    m = np.isin(z["reason"], [0, 2]) & (z["snr"] >= 6) & (z["snr"] < 14)
    return z["frame"][m], g[m], z["resid"][m], z["cos_pl"][m]
fr, g, re, co = load(f"{O}/h5_bp/cx")
fr2, g2, re2, co2 = load("/nvme/neuropixels/tetrode_data/2026-11-07_09-29-59/sortings_carry/main")
print("group  donors     SD1 resid  SD1 cos | hybrid planted resid  cos")
for gg in sorted(d.target_group.unique()):
    t = np.sort(np.concatenate([np.load(f"{O}/donors/{n}.npz")["truth"] for n in d.name[d.target_group == gg]]))
    k = np.flatnonzero(g == gg)
    i = np.clip(np.searchsorted(t, fr[k]), 1, len(t) - 1)
    k = k[np.minimum(np.abs(t[i] - fr[k]), np.abs(t[i - 1] - fr[k])) <= 10]
    k2 = g2 == gg
    print(f"{gg:>5}  {','.join(d.name[d.target_group == gg]):9}  {np.median(re2[k2]) if k2.any() else np.nan:>8.2f}  {np.median(co2[k2]) if k2.any() else np.nan:>6.2f}  | {np.median(re[k]):>8.2f}  {np.median(co[k]):>14.2f}")
