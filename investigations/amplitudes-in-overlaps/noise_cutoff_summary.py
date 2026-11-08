"""Per recording and amplitude set of noise_cutoff_check.py: units, the cutoff's median, maximum, NaN count and
units at 5 or more, the ratio's median, the low-region bins, smallest and largest amplitude over the unit's
median, and the cutoff's change from the set "all", leaving out TT3's and TT13's units. Also the number of fits
left out of carry5.

Argument: the results folder holding noise_cutoff_check_<experiment>.csv."""
import sys

import pandas as pd

R = sys.argv[1]
d = pd.concat([pd.read_csv(f"{R}/noise_cutoff_check_{e}.csv") for e in ("TTM-003-48H", "TTM-003-48H-2")])
d = d[~d.tetrode.isin([3, 13])]
order = ["all", "pos", "iso1", "iso2", "rand10", "cut10", "rand20", "cut20", "rand30", "cut30", "carry5",
         "cut10_carry5", "cut20_carry5", "cut30_carry5"]
base = d[d.set == "all"].set_index(["exp", "unit"]).cutoff
d["delta"] = d.cutoff - base.reindex(pd.MultiIndex.from_frame(d[["exp", "unit"]])).to_numpy()
g = d.groupby(["exp", "set"]).agg(units=("unit", "size"), cutoff_median=("cutoff", "median"),
                                  cutoff_max=("cutoff", "max"), cutoff_nan=("cutoff", lambda v: int(v.isna().sum())),
                                  units_cutoff_ge_5=("cutoff", lambda v: int((v >= 5).sum())),
                                  ratio_median=("ratio", "median"), low_bins_median=("low_bins", "median"),
                                  min_rel_median=("min_rel", "median"), max_rel_median=("max_rel", "median"),
                                  change_median=("delta", "median"), change_abs_max=("delta", lambda v: v.abs().max()))
g = g.reset_index()
g["set"] = pd.Categorical(g.set, order)
g.sort_values(["exp", "set"]).to_csv(f"{R}/noise_cutoff_summary.csv", index=False, float_format="%.4g")
n = d.pivot_table(index=["exp", "unit"], columns="set", values="n")
print("fits over 5 times the unit's median a:", (n["all"] - n["carry5"]).groupby("exp").sum().astype(int).to_dict())
