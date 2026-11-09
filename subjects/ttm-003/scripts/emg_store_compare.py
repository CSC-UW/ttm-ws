"""Old (TT1/8/16) against new (TT5/8/12) synthetic EMG store for TTM-003-48H.

Args: old store, new store, sampled-window parquet (emg_tetrode_sets.py), out prefix.
Checks the new store against the TT5_8_12 column of the sampled windows (and the old store
against TT1_8_16 as the control), then compares old and new over the whole session.
"""
import sys

import numpy as np
import pandas as pd
import xarray as xr

OLD, NEW, SAMPLED, OUT = sys.argv[1:5]
old = xr.open_zarr(OLD).load()
new = xr.open_zarr(NEW).load()
print("old attrs", old.attrs)
print("new attrs", new.attrs)
print("sizes", dict(old.sizes), dict(new.sizes))
t_old, t_new = old.time.values, new.time.values
print("time equal:", t_old.shape == t_new.shape and np.allclose(t_old, t_new))

samp = pd.read_parquet(SAMPLED)
rows = []
for w, g in samp.groupby("win_start"):
    g = g[(g.time >= w + 30) & (g.time <= g.time.max() - 30)]
    hi = np.clip(np.searchsorted(t_new, g.time.values), 1, len(t_new) - 1)
    idx = np.where(np.abs(t_new[hi - 1] - g.time.values) <= np.abs(t_new[hi] - g.time.values), hi - 1, hi)
    lag = np.abs(t_new[idx] - g.time.values).max()
    for store, ds, col in (("new", new, "TT5_8_12"), ("old", old, "TT1_8_16")):
        a = ds["per_window"].values[idx]
        b = g[col].values
        rows.append(dict(win_start=w, store=store, column=col, n=len(b), max_dt=lag,
                         r=np.corrcoef(a, b)[0, 1], max_abs_diff=np.abs(a - b).max(),
                         median_store=np.median(a), median_sampled=np.median(b)))
check = pd.DataFrame(rows)
check.to_csv(f"{OUT}_sampled_check.csv", index=False)
print(check.groupby("store")[["r", "max_abs_diff", "max_dt"]].describe().T.to_string())

fs = 20
out = []
for var in ("per_window", "global"):
    a, b = old[var].values, new[var].values
    ok = np.isfinite(a) & np.isfinite(b)
    for smooth_s in (0, 10, 60):
        if smooth_s:
            k = np.ones(smooth_s * fs) / (smooth_s * fs)
            aa, bb = np.convolve(np.where(ok, a, 0), k, "same"), np.convolve(np.where(ok, b, 0), k, "same")
        else:
            aa, bb = a, b
        out.append(dict(var=var, smooth_s=smooth_s, r=np.corrcoef(aa[ok], bb[ok])[0, 1],
                        old_median=np.median(a[ok]), new_median=np.median(b[ok]),
                        old_p5=np.percentile(a[ok], 5), old_p95=np.percentile(a[ok], 95),
                        new_p5=np.percentile(b[ok], 5), new_p95=np.percentile(b[ok], 95),
                        n_nan_old=int((~np.isfinite(a)).sum()), n_nan_new=int((~np.isfinite(b)).sum())))
whole = pd.DataFrame(out)
whole.to_csv(f"{OUT}_whole.csv", index=False)
print(whole.to_string())

spans = {"fail_2287_2700": (2287, 2700), "fail_96900_97560": (96900, 97560)}
srows = []
for name, (s0, s1) in spans.items():
    m = (t_new >= s0) & (t_new < s1)
    for var in ("per_window", "global"):
        a, b = old[var].values[m], new[var].values[m]
        srows.append(dict(span=name, var=var, old_median=np.median(a), old_iqr=np.subtract(*np.percentile(a, [75, 25])),
                          new_median=np.median(b), new_iqr=np.subtract(*np.percentile(b, [75, 25])),
                          r=np.corrcoef(a, b)[0, 1]))
spans_df = pd.DataFrame(srows)
spans_df.to_csv(f"{OUT}_fail_spans.csv", index=False)
print(spans_df.to_string())
