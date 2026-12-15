"""The run's additions at one re-seed that accepted spikes in the run: their metrics in the run, and the nearest
addition of B, C and D on the same tetrode (shift-cosine). args: run_dir cmp_dir window run_units_csv"""
import sys, ast, re, numpy as np, pandas as pd
from ttm import carry as cr
from ttm.tracking import cosine_from_templates
run, cmp, w, units = sys.argv[1], sys.argv[2], int(sys.argv[3]), sys.argv[4]
added = ast.literal_eval(re.search(rf"reseed after window {w}: \+\d+ units (\[.*\])", open(f"{run}/ttm-sort.log").read())[1])
bk = cr.Bank.load(f"{run}/carry/bank_w{w:02d}.npz")
u = pd.read_csv(units).set_index("unit_id")
z = {t: np.load(f"{cmp}/added_{t}.npz") for t in "BCD"}
off = {"B": 1000, "C": 1000, "D": 2000}
rows = []
for uid, g, _ in added:
    if u.loc[uid, "num_spikes"] == 0:
        continue
    t = bk.T[list(bk.ids).index(uid)]
    row = dict(unit=uid, tetrode=f"TT{g + 1}", spikes=int(u.loc[uid, "num_spikes"]), isi_ratio=round(u.loc[uid, "isi_violations_ratio"], 3),
               l_ratio=round(u.loc[uid, "l_ratio"], 1), isolation=round(u.loc[uid, "isolation_distance"], 1))
    for k, zz in z.items():
        m = zz["group"] == g
        cs = [(cosine_from_templates(t, T, max_shift_samples=10), int(i) + off[k]) for T, i in zip(zz["T"][m], zz["ids"][m])]
        c, i = max(cs, default=(np.nan, -1))
        row[k] = f"{i} ({c:.2f})" if i > 0 else "none"
    rows.append(row)
print(pd.DataFrame(rows).to_string(index=False))
print("run median, sorted units with 1,000 spikes or more:",
      u[(~u.is_mua.astype(bool)) & (u.num_spikes >= 1000)][["isi_violations_ratio", "l_ratio", "isolation_distance"]].median().round(3).to_dict())
