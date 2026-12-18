"""A unit's carried template in two runs, window by window (carry/bank_wNN.npz): its accepted spikes in each run
(carry/spikes_wNN.npz, reason 0; "no fits" where the run fitted it nowhere, as when retired), shift-cosine between the runs'
templates of that unit, and in each run the unit of its tetrode, other than itself, with the closest template.
args: run_a run_b unit first_window"""
import sys, pathlib, numpy as np
from ttm import carry as cr
from ttm.tracking import cosine_from_templates
ra, rb, u, w0 = pathlib.Path(sys.argv[1]), pathlib.Path(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4])
def nearest(bank, t, g):
    cs = [(float(cosine_from_templates(t, bank.T[i], max_shift_samples=10)), int(bank.ids[i]))
          for i in np.flatnonzero(bank.group == g) if bank.ids[i] != u]
    return max(cs)
def accepted(run, w):
    z = np.load(run / "carry" / f"spikes_w{w:02d}.npz")
    m = z["unit"] == u
    return int((m & (z["reason"] == 0)).sum()) if m.any() else "no fits"
for w in range(w0, 96):
    A, B = (cr.Bank.load(r / "carry" / f"bank_w{w:02d}.npz") for r in (ra, rb))
    if u not in A.ids or u not in B.ids:
        print(f"w{w}: in {ra.name} {u in A.ids}, in {rb.name} {u in B.ids}"); continue
    ta, tb = A.T[A.ids == u][0], B.T[B.ids == u][0]
    g = int(A.group[A.ids == u][0])
    ca, cb = nearest(A, ta, g), nearest(B, tb, g)
    print(f"w{w}: accepted {ra.name} {accepted(ra, w)}, {rb.name} {accepted(rb, w)}; {u} {ra.name} vs {rb.name} {cosine_from_templates(ta, tb, max_shift_samples=10):.3f}; nearest in "
          f"{ra.name} {ca[1]} {ca[0]:.3f}, in {rb.name} {cb[1]} {cb[0]:.3f}")
