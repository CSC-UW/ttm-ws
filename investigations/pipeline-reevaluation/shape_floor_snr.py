"""What the shape floor (cos_pl >= 0.5) means in snr terms: fits of window 0 that passed the snr floor
(reasons 0 and 2), binned by matched-filter snr, share with cos_pl under 0.5, and the effective
dimension D = snr^2 (1/cos^2 - 1) that cos = snr / sqrt(snr^2 + D) implies.
~/projects/ttm-ws/.venv/bin/python shape_floor_snr.py RUN/carry/spikes_w00.npz [...]"""
import sys, numpy as np
for p in sys.argv[1:]:
    z = np.load(p)
    m = np.isin(z["reason"], [0, 2]) & np.isfinite(z["cos_pl"]) & np.isfinite(z["snr"])
    s, c = z["snr"][m], z["cos_pl"][m]
    print(p.split("/")[-4:-2], f"{m.sum():,} fits past the snr floor, {np.mean(c < 0.5):.3f} under cos 0.5")
    D = s**2 * (1 / np.clip(c, 1e-3, 1)**2 - 1)
    print(f"  implied D: median {np.median(D):.0f} (snippet is 90 x 4 = 360 values)")
    for lo, hi in [(4.5, 6), (6, 8), (8, 10), (10, 14), (14, 20), (20, 1e9)]:
        k = (s >= lo) & (s < hi)
        print(f"  snr {lo:>4}-{hi if hi < 1e9 else 'inf':<4}: n {k.sum():>9,}  median cos {np.median(c[k]):.2f}  share under 0.5 {np.mean(c[k] < 0.5):.3f}")
