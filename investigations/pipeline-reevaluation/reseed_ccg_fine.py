"""Cross-correlograms of t45s45 re-seed pairs at 0.25 ms from -5 to 5 ms, and unit rates before and after a re-seed
(t45s45 and main, TTM-003-48H).

PYTHONPATH=packages/ttm/src .venv/bin/python reseed_ccg_fine.py
"""
import numpy as np, spikeinterface as si
R = "/nvme/neuropixels/tetrode_data/2026-10-20_09-02-12/sortings_carry"
s = si.load(f"{R}/t45s45/sorting"); fs = s.sampling_frequency
tr = {int(u): s.get_unit_spike_train(u) for u in s.unit_ids}
m = si.load(f"{R}/main/sorting"); trm = {int(u): m.get_unit_spike_train(u) for u in m.unit_ids}
def fine(x, y, lo, hi):
    x = x[(x >= lo) & (x < hi)]; y = y[(y >= lo) & (y < hi)]
    wb = int(5e-3 * fs); edges = np.arange(-wb, wb + 1, int(0.25e-3 * fs) or 1)
    j0 = np.searchsorted(y, x - wb); j1 = np.searchsorted(y, x + wb)
    d = np.concatenate([y[a:b] - xi for xi, a, b in zip(x, j0, j1)])
    c, _ = np.histogram(d, edges); return c
for a, b in ((28, 2016), (27, 2029), (15, 2041), (27, 28)):
    lo = max(tr[a][0], tr[b][0]); hi = min(tr[a][-1], tr[b][-1])
    c = fine(tr[a], tr[b], lo, hi)
    print(f"{a} x {b}, 0.25 ms bins from -5 to 5 ms:", " ".join(str(v) for v in c))
H = int(1800 * fs)
def rate(t, w0, w1): return np.sum((t >= w0 * H) & (t < w1 * H)) / ((w1 - w0) * 1800)
print("rates (Hz) in windows 13-24 vs 25-36 (hours 6.5-12.5 vs 12.5-18.5):")
for u in (28, 2016, 26, 27, 2015):
    print(f"  t45s45 {u}: {rate(tr[u], 13, 25):.2f} -> {rate(tr[u], 25, 37):.2f}")
for u in (21, 22):
    print(f"  main {u}: {rate(trm[u], 13, 25):.2f} -> {rate(trm[u], 25, 37):.2f}")
print("rates in windows 61-72 vs 73-84 (hours 30.5-36.5 vs 36.5-42.5):")
for u in (13, 14, 15, 2014, 2040, 2041):
    print(f"  t45s45 {u}: {rate(tr[u], 61, 73):.2f} -> {rate(tr[u], 73, 85):.2f}")
for u in (2005, 2003, 9, 10):
    print(f"  main {u}: {rate(trm[u], 61, 73):.2f} -> {rate(trm[u], 73, 85):.2f}")
