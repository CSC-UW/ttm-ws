"""Summary tables of census.py for both recordings.

census_summary.csv: per recording, the fits, the large fits (amplitude over 10 times the median of their unit's
accepted fits in the window) and their neighbours, leaving out fits inside bad intervals (reason 5) where
stated. A fit that neighbours several large fits is counted once.
large_by_tetrode.csv: per recording and tetrode, the large fits outside bad intervals and those accepted.
template_changes.csv: per unit and window, every change over 0.3 of the template's norm from one window's
bank to the next.

Arguments: the folder with census.py's outputs, the results folder."""
import sys

import numpy as np
import pandas as pd

A, R = sys.argv[1:3]
rows, tet, tpl = [], [], []
for e in ("TTM-003-48H", "TTM-003-48H-2"):
    W = pd.read_csv(f"{A}/census_{e}_windows.csv")
    F = pd.read_csv(f"{A}/census_{e}_fits.csv")
    N = pd.read_csv(f"{A}/census_{e}_neighbours.csv")
    T = pd.read_csv(f"{A}/census_{e}_templates.csv")
    Fo = F[F.reason != 5]
    ko = pd.MultiIndex.from_frame(Fo[["frame", "unit"]])
    of_outside = pd.MultiIndex.from_arrays([N.large_frame, N.large_unit]).isin(ko)
    No = N[(N.rel <= 10) & (N.reason != 5) & of_outside]
    No = No.drop_duplicates(["frame", "unit"])
    rows.append({"exp": e, "fits": int(W.fits.sum()), "accepted": int(W.accepted.sum()),
                 "fits_outside_bad": int(W.fits_outside_bad.sum()),
                 "accepted_share_outside_bad": W.accepted.sum() / W.fits_outside_bad.sum(),
                 "large": len(F), "large_outside_bad": len(Fo), "large_accepted": int((F.reason == 0).sum()),
                 "large_outside_bad_over_100": int((Fo.rel > 100).sum()),
                 "large_outside_bad_max_rel": float(Fo.rel.max()),
                 "windows_with_large_outside_bad": int((W.large_outside_bad > 0).sum()),
                 "large_outside_bad_per_window_median": float(W.large_outside_bad.median()),
                 "large_outside_bad_with_large_neighbour": float((Fo.n_neighbours_large > 0).mean()),
                 "neighbours": len(No), "neighbours_accepted_share": float((No.reason == 0).mean()),
                 "neighbours_shape_rejected_share": float((No.reason == 2).mean()),
                 "neighbours_snr_below_0_share": float((No.snr < 0).mean()),
                 "neighbours_abs_snr_over_100_share": float((No.snr.abs() > 100).mean()),
                 "template_change_median": float(T.rel_change.median()),
                 "template_change_p99": float(T.rel_change.quantile(0.99)),
                 "template_changes_over_0.3": int((T.rel_change > 0.3).sum())})
    t = Fo.groupby("tetrode").agg(large_outside_bad=("unit", "size"),
                                  large_accepted=("reason", lambda v: int((v == 0).sum()))).reset_index()
    t.insert(0, "exp", e)
    tet.append(t)
    tpl.append(T[T.rel_change > 0.3])
pd.DataFrame(rows).to_csv(f"{R}/census_summary.csv", index=False, float_format="%.4g")
pd.concat(tet).to_csv(f"{R}/large_by_tetrode.csv", index=False)
pd.concat(tpl).to_csv(f"{R}/template_changes.csv", index=False, float_format="%.4g")
print(pd.DataFrame(rows).T.to_string())
print(pd.concat(tpl).to_string(index=False))
