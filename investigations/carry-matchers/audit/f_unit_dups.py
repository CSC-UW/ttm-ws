"""Per unit: share of its gated w35 spikes at window 55 that are close-pair second spikes the fixed objective would
not admit, against how far its w35 template moved by window 66 (relative to the circus re-run's). Read-only."""
import numpy as np
from scipy.stats import spearmanr
P = "/nvme/neuropixels/tetrode_data/2026-05-27_09-07-52/sortings_seed42_pcafix/track_eval/wobble_span"
rows = np.load("c_gainU_w35_w55_lag7_gated.npy")
z55 = np.load(f"{P}/span_w35/raw/w55.npz")
thr = float(z55["threshold"])
dup = rows[:, 2] <= thr
u2 = rows[:, 6].astype(int)
ids = z55["ids"]
n = np.bincount(z55["cluster_index"][z55["r"] >= 0.6], minlength=len(ids))
d = np.bincount(u2[dup], minlength=len(ids))
share = np.where(n > 0, d / np.maximum(n, 1), np.nan)
def cos(a, b):
    return float((a * b).sum() / np.sqrt((a * a).sum() * (b * b).sum()))
T0 = dict(zip(ids.tolist(), z55["templates4"]))
out = {}
for arm in ["w35", "circus", "w35a"]:
    z = np.load(f"{P}/span_{arm}/raw/w66.npz")
    T = dict(zip(z["ids"].tolist(), z["templates4"]))
    out[arm] = np.array([1 - cos(T[u], T0[u]) if u in T else np.nan for u in ids.tolist()])
    out[arm + "_scale"] = np.array([np.abs(T[u]).max() / np.abs(T0[u]).max() if u in T else np.nan for u in ids.tolist()])
ok = (n >= 1000) & np.isfinite(out["w35"]) & np.isfinite(out["circus"])
print(f"units with >=1000 gated spikes at w55: {ok.sum()}; duplicate share median {np.nanmedian(share[ok])*100:.2f} %, "
      f"90th pct {np.nanpercentile(share[ok], 90)*100:.2f} %, max {np.nanmax(share[ok])*100:.2f} %")
top = np.argsort(-np.nan_to_num(share * ok))[:8]
for k in top:
    print(f"  unit {ids[k]} TT{z55['groups'][k]+1 if z55['groups'].min()==0 else z55['groups'][k]}: {n[k]:,d} spikes, "
          f"duplicates {d[k]:,d} ({share[k]*100:.1f} %); 1-cos w55->w66: w35 {out['w35'][k]:.3f}, circus {out['circus'][k]:.3f}; "
          f"peak scale w35 {out['w35_scale'][k]:.2f}, circus {out['circus_scale'][k]:.2f}")
x = share[ok]
for key in ["w35", "w35_scale"]:
    yv = out[key][ok] - (out["circus"][ok] if key == "w35" else out["circus_scale"][ok])
    r, p = spearmanr(x, yv)
    print(f"spearman(duplicate share, {key} minus circus) = {r:.2f} (p {p:.2g}, n {ok.sum()})")
