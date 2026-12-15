"""Each of B's additions against the run's additions on its tetrode (shift-cosine). args: run_dir cmp_dir window"""
import sys, numpy as np
from ttm import carry as cr
from ttm.tracking import cosine_from_templates
run, cmp, w = sys.argv[1], sys.argv[2], int(sys.argv[3])
bk = cr.Bank.load(f"{run}/carry/bank_w{w:02d}.npz")
B = np.load(f"{cmp}/added_B.npz")
first = int(B["ids"].min())
for i, bid in enumerate(B["ids"]):
    g, t = B["group"][i], B["T"][i]
    m = (bk.group == g) & (bk.ids >= first)
    cs = sorted(((cosine_from_templates(t, T, max_shift_samples=10), int(u)) for T, u in zip(bk.T[m], bk.ids[m])), reverse=True)[:2]
    print(f"B {bid} (carried as {bid + 1000}), group {g}: nearest run additions {[(u, round(c, 3)) for c, u in cs]}")
