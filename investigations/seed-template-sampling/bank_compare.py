"""One tetrode's templates in two runs' banks after a re-seed (carry/bank_wNN.npz): shift-cosine of each of the
given units of run B to every template of that tetrode in both banks. args: run_a run_b window group unit ..."""
import sys, pathlib, numpy as np
from ttm import carry as cr
from ttm.tracking import cosine_from_templates
ra, rb, w, g = pathlib.Path(sys.argv[1]), pathlib.Path(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4])
A, B = (cr.Bank.load(r / "carry" / f"bank_w{w:02d}.npz") for r in (ra, rb))
ia, ib = np.flatnonzero(A.group == g), np.flatnonzero(B.group == g)
print(f"w{w} TT{g + 1}: {ra.name} ids {A.ids[ia].tolist()}, {rb.name} ids {B.ids[ib].tolist()}")
for u in map(int, sys.argv[5:]):
    t = B.T[np.flatnonzero(B.ids == u)[0]]
    for name, bank, idx in ((ra.name, A, ia), (rb.name, B, ib)):
        cs = {int(bank.ids[i]): round(float(cosine_from_templates(t, bank.T[i], max_shift_samples=10)), 3) for i in idx if bank.ids[i] != u or bank is A}
        print(f"  {rb.name} {u} vs {name}: {cs}")
