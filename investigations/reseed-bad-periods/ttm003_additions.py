"""Shift-cosine of B's and D's additions in TTM-003-48H's re-seed after window 48 to the run's additions 2024 and
2025 on the same tetrode (templates of the run's bank_w48.npz)."""
import numpy as np
from ttm import carry as cr
from ttm.tracking import cosine_from_templates
cmp = "/ssd-raid0/neuropixels/tetrode_data/2026-10-20_09-02-12/sortings_carry/reseedfix_test/cmp_w48"
bank = cr.Bank.load("/nvme/neuropixels/tetrode_data/2026-10-20_09-02-12/sortings_carry/main/carry/bank_w48.npz")
for t, plus in (("B", 1000), ("D", 2000)):
    z = np.load(f"{cmp}/added_{t}.npz")
    for i, g, T in zip(z["ids"], z["group"], z["T"]):
        for rid in (2024, 2025):
            k = list(bank.ids).index(rid)
            if bank.group[k] == g:
                c = cosine_from_templates(T, bank.T[k][:, :T.shape[1]], max_shift_samples=10)
                print(f"{t}'s {int(i) + plus} (group {int(g)}) to the run's {rid}: {c:.3f}")
