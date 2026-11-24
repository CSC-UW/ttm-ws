"""Per-unit drift and estimate noise from a finished carry's banks, and the blend they would imply.

The rebuild writes T_out = (1 - b) T_in + b est, so est = (T_out - (1 - b) T_in) / b for rebuilt units. Per unit
(>= 36 rebuilt windows), gamma(k) is the mean over window pairs k apart of ||est_{t+k} - est_t||^2 per sample.
Under a random walk (variance q per window) plus independent estimate noise (variance r), gamma(k) = 2r + kq,
fitted on k = 1 to 12; the steady-state Kalman gain of that model solves K^2 / (1 - K) = q / r. "linearity" is
(gamma(24) - gamma(12)) / (gamma(12) - gamma(1)) x 11/12, 1 for a random walk and below 1 where changes revert.
r is compared with the white-noise prediction, wire noise^2 / n_used. The time course is the lag-1 change
||est_t - est_{t-1}||^2 per sample over each unit's fitted 2r, in 3 h blocks.
~/projects/ttm-ws/.venv/bin/python blend_drift.py RUN [N_WINDOWS]"""
import sys

import numpy as np

run = sys.argv[1]
n_win = int(sys.argv[2]) if len(sys.argv) > 2 else 96
B = 0.2
est, pred_r = {}, {}
for w in range(n_win):
    bi, bo = np.load(f"{run}/carry/bankin_w{w:02d}.npz"), np.load(f"{run}/carry/bank_w{w:02d}.npz")
    io = {u: i for i, u in enumerate(bo["ids"].tolist())}
    ng = {g: i for i, g in enumerate(bo["noise_groups"].tolist())}
    for i, (u, g) in enumerate(zip(bi["ids"].tolist(), bi["group"].tolist())):
        j = io.get(u)
        if j is None or bo["n_used"][j] == 0:
            continue
        est.setdefault(u, {})[w] = (bo["T"][j].astype(float) - (1 - B) * bi["T"][i].astype(float)) / B
        if g in ng:
            pred_r.setdefault(u, {})[w] = np.mean(bo["noise"][ng[g]] ** 2) / bo["n_used"][j]

rows, lag1 = [], []
for u, d in est.items():
    ws = sorted(d)
    if len(ws) < 36:
        continue
    gam = [np.mean([np.mean((d[w + k] - d[w]) ** 2) for w in ws if w + k in d]) for k in range(1, 25)]
    (c0, q), *_ = np.linalg.lstsq(np.c_[np.ones(12), np.arange(1, 13)], gam[:12], rcond=None)
    r = c0 / 2
    lam = q / r
    K = 2 * lam / (lam + np.sqrt(lam ** 2 + 4 * lam))
    rp = np.median(list(pred_r[u].values())) if u in pred_r else np.nan
    rows.append((r, rp, q, K, (gam[23] - gam[11]) / (gam[11] - gam[0]) * 11 / 12))
    lag1 += [(w, np.mean((d[w] - d[w - 1]) ** 2) / (2 * r)) for w in ws if w - 1 in d]
r, rp, q, K, lin = np.array(rows).T
pct = [10, 25, 50, 75, 90]
print(f"{len(rows)} units; percentiles {pct}")
print("  r (estimate noise per sample)  ", np.round(np.percentile(r, pct), 4))
print("  r / white-noise prediction     ", np.round(np.nanpercentile(r / rp, pct), 2))
print("  q (drift per window per sample)", np.round(np.percentile(q, pct), 4))
print("  implied Kalman gain            ", np.round(np.percentile(K, pct), 2))
print("  linearity                      ", np.round(np.percentile(lin, pct), 2))
w, x = np.array(lag1).T
print("lag-1 change over 2r, by 3 h block: median / 90th percentile")
for blk in range(int(w.max()) // 6 + 1):
    m = (w // 6) == blk
    if m.any():
        print(f"  {3 * blk:2d}-{3 * blk + 3:2d} h  {np.median(x[m]):.2f} / {np.percentile(x[m], 90):.2f}")
print(f"share of unit-windows with lag-1 change over 3 x 2r: {np.mean(x > 3):.3f}")
