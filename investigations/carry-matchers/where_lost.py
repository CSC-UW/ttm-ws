"""Where the stage A arms lose ground-truth spikes, windows 0 and 1 (the starting templates).

Per arm: the share of ground-truth spikes with a fit of their own unit within 10 samples (any
admission outcome), the share accepted, and the share with no fit of their own unit but a fit of
another unit there. For the nearest own fit of each fitted spike: medians of its snr, peeled cosine
and amplitude over the unit's median accepted amplitude, and for those not accepted, the admission
reason (snr under 4.5 or under the relative floor, shape, refractory, in a bad period).

Run: .venv/bin/python investigations/carry-matchers/where_lost.py
"""

import pathlib
import sys

import numpy as np

sys.path.insert(0, str(pathlib.Path(__file__).parent.parent / "carry-bakeoff"))
import _bake as bk  # noqa: E402
import score as sc  # noqa: E402

R = bk.BAKE / "matchers"
ARMS = ("A_omp_stock", "A_omp_fixed", "A_wob_stock_t0", "A_wob_fixed_t0")


def nearest(sorted_frames, ref):
    j = np.clip(np.searchsorted(sorted_frames, ref), 1, sorted_frames.size - 1)
    return np.where(np.abs(sorted_frames[j] - ref) < np.abs(sorted_frames[j - 1] - ref), j, j - 1)


def main():
    gt = np.load(bk.BAKE / "gt.npz")
    for w in (0, 1):
        mw = (gt["frame"] >= w * bk.WIN) & (gt["frame"] < (w + 1) * bk.WIN)
        gfr, gun = gt["frame"][mw], gt["unit"][mw]
        print(f"window {w}: {gfr.size:,d} ground-truth spikes")
        for arm in ARMS:
            sp = np.load(R / arm / f"spikes_w{w:02d}.npz")
            fit, acc, other = (np.zeros(gfr.size, bool) for _ in range(3))
            snr, cos, arel = (np.full(gfr.size, np.nan) for _ in range(3))
            why = {"snr<4.5": 0, "floor": 0, "shape": 0, "refractory": 0, "bad": 0}
            for i in np.unique(gun):
                m, u = gun == i, 1000 + i
                mu = sp["unit"] == u
                o = np.argsort(sp["frame"][mu])
                f_u, r_u = sp["frame"][mu][o], sp["reason"][mu][o]
                s_u, c_u, a_u = sp["snr"][mu][o], sp["cos_pl"][mu][o], sp["a"][mu][o]
                med = np.median(a_u[r_u == 0]) if (r_u == 0).any() else np.nan
                fit[m] = sc.near(gfr[m], f_u)
                acc[m] = sc.near(gfr[m], f_u[r_u == 0])
                other[m] = ~fit[m] & sc.near(gfr[m], np.sort(sp["frame"][~mu]))
                idx = np.flatnonzero(m)[fit[m]]
                if idx.size:
                    jj = nearest(f_u, gfr[idx])
                    snr[idx], cos[idx], arel[idx] = s_u[jj], c_u[jj], a_u[jj] / med
                    lost = ~acc[idx]
                    r, s = r_u[jj][lost], s_u[jj][lost]
                    why["snr<4.5"] += int(((r == 1) & (s < 4.5)).sum())
                    why["floor"] += int(((r == 1) & (s >= 4.5)).sum())
                    why["shape"] += int((r == 2).sum())
                    why["refractory"] += int((r == 3).sum())
                    why["bad"] += int((r == 5).sum())
            print(f"  {arm:15s} fitted {fit.mean():.3f}, accepted {acc.mean():.3f}, other unit only {other.mean():.3f};"
                  f" fitted: snr {np.nanmedian(snr):.2f}, cos_pl {np.nanmedian(cos):.3f},"
                  f" a/median {np.nanmedian(arel):.3f}; not accepted: {why}")


if __name__ == "__main__":
    main()
