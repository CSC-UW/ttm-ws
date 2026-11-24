"""Shape-floor rejection by snr in window 0: hybrid h5_bp/cx fits on the planted tetrodes split into those
within 10 samples of a planted spike on that tetrode and the rest, and SD1 main (no donors) on the same
tetrodes. Fits past the snr floor (reasons 0 and 2).
~/projects/ttm-ws/.venv/bin/python shape_bias_planted.py"""
import numpy as np, pandas as pd
O = "/Volumes/scratch/gfindlay/ttm_pipeline_reeval/hybrid"
d = pd.read_csv("/Users/gfindlay@ad.wisc.edu/projects/ttm-ws/investigations/pipeline-reevaluation/hybrid/donors.csv")
groups = sorted(d.target_group.unique())
def fits(run):
    z = np.load(f"{run}/carry/spikes_w00.npz"); bk = np.load(f"{run}/carry/bankin_w00.npz")
    gmap = dict(zip(bk["ids"].tolist(), bk["group"].tolist()))
    g = np.array([gmap[u] for u in z["unit"]])
    m = np.isin(z["reason"], [0, 2]) & np.isfinite(z["cos_pl"]) & np.isin(g, groups)
    return z["frame"][m], g[m], z["snr"][m], z["cos_pl"][m]
fr, g, s, c = fits(f"{O}/h5_bp/cx")
planted = np.zeros(fr.size, bool)
for gg in groups:
    t = np.sort(np.concatenate([np.load(f"{O}/donors/{n}.npz")["truth"] for n in d.name[d.target_group == gg]]))
    k = np.flatnonzero(g == gg)
    i = np.clip(np.searchsorted(t, fr[k]), 1, len(t) - 1)
    planted[k] = np.minimum(np.abs(t[i] - fr[k]), np.abs(t[i - 1] - fr[k])) <= 10
fr2, g2, s2, c2 = fits("/nvme/neuropixels/tetrode_data/2026-11-07_09-29-59/sortings_carry/main")
bins = [(4.5, 6), (6, 8), (8, 10), (10, 14), (14, 20), (20, 1e9)]
rows = []
for name, ss, cc in (("hybrid, at a planted spike", s[planted], c[planted]), ("hybrid, elsewhere", s[~planted], c[~planted]),
                     ("SD1 without donors", s2, c2)):
    print(f"{name}: {ss.size:,} fits, {np.mean(cc < 0.5):.3f} under cos 0.5")
    for lo, hi in bins:
        k = (ss >= lo) & (ss < hi)
        print(f"   snr {lo:>4}-{hi if hi < 1e9 else 'inf':<4}: n {k.sum():>8,}  median cos {np.median(cc[k]) if k.any() else np.nan:.2f}  under 0.5 {np.mean(cc[k] < 0.5) if k.any() else np.nan:.3f}")
