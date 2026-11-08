"""Fits with very large amplitudes in one carry run, over all windows, and what is next to them.

Per fit of spikes_wNN.npz: the stored amplitude a over the median a of its unit's accepted fits in the window
(rel), and the least-squares amplitude of the unit's template on the fit's neighbour-subtracted snippet,
a_ls = snr x sigma / template norm (the snippet adds the fit's own a x template back, so a_ls does not depend
on the fit's own a). A fit is large when rel > 10.

For each large fit, the other fits of its tetrode whose snippets overlap its template (frames within 89
samples) are its neighbours. Their scores were computed against a model holding the large fit's a.

Per unit and window, the template change from the bank matched in window w to the bank matched in w + 1.

Arguments: experiment, output folder. Writes census_<experiment>_fits.csv (the large fits),
census_<experiment>_neighbours.csv (their neighbours), census_<experiment>_windows.csv (per window counts)
and census_<experiment>_templates.csv (per unit and window)."""
import glob
import sys

import numpy as np
import pandas as pd

TD = "/nvme/neuropixels/tetrode_data"
S = {"TTM-003-48H": "2026-10-20_09-02-12", "TTM-003-48H-2": "2026-11-03_09-01-38"}
EXP, OUT = sys.argv[1], sys.argv[2]
SPAN = 89
run = f"{TD}/{S[EXP]}/sortings_carry/main"
files = sorted(glob.glob(f"{run}/carry/spikes_w*.npz"))
big_rows, nb_rows, win_rows, tpl_rows = [], [], [], []
prev = None
for f in files:
    w = int(f[-6:-4])
    z = np.load(f)
    b = np.load(f"{run}/carry/bankin_w{w:02d}.npz")
    ids, grp, T, sig = b["ids"], b["group"], b["T"].astype(np.float64), b["sigma"]
    tn = np.sqrt((T ** 2).sum(axis=(1, 2)))
    kof = pd.Series(np.arange(ids.size), index=ids)
    un = z["unit"]
    k = kof.loc[un].to_numpy()
    fr, a, snr, cos, rs = z["frame"].astype(np.int64), z["a"].astype(np.float64), z["snr"], z["cos_pl"], z["reason"]
    g = grp[k]
    acc = rs == 0
    med = pd.Series(a[acc]).groupby(k[acc]).median()
    rel = a / med.reindex(k).to_numpy()
    a_ls = snr * sig[k] / tn[k]
    big = np.flatnonzero(rel > 10)
    win_rows.append({"exp": EXP, "w": w, "fits": fr.size, "accepted": int(acc.sum()),
                     "fits_outside_bad": int((rs != 5).sum()), "large_outside_bad": int((rs[big] != 5).sum()),
                     "large": big.size,
                     "large_accepted": int(acc[big].sum()), "rel_gt_3": int((rel > 3).sum()),
                     "rel_gt_100": int((rel > 100).sum())})
    order = np.lexsort((fr, g))
    key = g[order].astype(np.int64) * 10**12 + fr[order]
    for i in big:
        lo = np.searchsorted(key, g[i] * 10**12 + fr[i] - SPAN)
        hi = np.searchsorted(key, g[i] * 10**12 + fr[i] + SPAN, "right")
        j = order[lo:hi]
        j = j[j != i]
        big_rows.append({"exp": EXP, "w": w, "frame": int(fr[i]), "unit": int(un[i]), "tetrode": int(g[i]) + 1,
                         "a": a[i], "rel": rel[i], "a_ls": a_ls[i], "snr": float(snr[i]), "cos_pl": float(cos[i]),
                         "reason": int(rs[i]), "n_neighbours": j.size, "n_neighbours_large": int((rel[j] > 10).sum())})
        for jj in j:
            nb_rows.append({"exp": EXP, "w": w, "large_frame": int(fr[i]), "large_unit": int(un[i]),
                            "frame": int(fr[jj]), "unit": int(un[jj]), "lag": int(fr[jj] - fr[i]),
                            "a": a[jj], "rel": rel[jj], "a_ls": a_ls[jj], "snr": float(snr[jj]),
                            "cos_pl": float(cos[jj]), "reason": int(rs[jj])})
    if prev is not None:
        pid, pT = prev
        for kk, u in enumerate(ids):
            m = np.flatnonzero(pid == u)
            if m.size:
                d = np.sqrt(((T[kk] - pT[m[0]]) ** 2).sum()) / np.sqrt((pT[m[0]] ** 2).sum())
                tpl_rows.append({"exp": EXP, "w_from": w - 1, "unit": int(u), "rel_change": float(d),
                                 "norm_ratio": float(tn[kk] / np.sqrt((pT[m[0]] ** 2).sum()))})
    prev = (ids, T)
    print(EXP, w, big.size, flush=True)
pd.DataFrame(big_rows).to_csv(f"{OUT}/census_{EXP}_fits.csv", index=False)
pd.DataFrame(nb_rows).to_csv(f"{OUT}/census_{EXP}_neighbours.csv", index=False)
pd.DataFrame(win_rows).to_csv(f"{OUT}/census_{EXP}_windows.csv", index=False)
pd.DataFrame(tpl_rows).to_csv(f"{OUT}/census_{EXP}_templates.csv", index=False)
