"""Pairs of t45s45 units on TTM-003-48H (re-seed units and the units they resemble, and control pairs of distinct units):
cross-correlogram within 1.5 ms over 10 to 20 ms, and refractory violations of each and of the two merged.

PYTHONPATH=packages/ttm/src .venv/bin/python reseed_ccg.py
"""
import numpy as np, spikeinterface as si
R = "/nvme/neuropixels/tetrode_data/2026-10-20_09-02-12/sortings_carry/t45s45"
s = si.load(f"{R}/sorting"); fs = s.sampling_frequency
tr = {int(u): s.get_unit_spike_train(u) for u in s.unit_ids}
PAIRS = [("TT8", 28, 2016, "dup?"), ("TT8", 27, 2015, "dup?"), ("TT8", 26, 2015, "dup?"), ("TT8", 27, 2029, "dup?"),
         ("TT8", 2015, 2029, "dup?"), ("TT8", 26, 27, "dup?"), ("TT5", 15, 2041, "dup?"), ("TT5", 13, 2041, "dup?"),
         ("TT8", 27, 28, "control: main 22 vs main 21"), ("TT5", 14, 17, "control"), ("TT5", 13, 16, "control"),
         ("TT4", 8, 9, "control"), ("TT12", 46, 43, "control")]
def ccg(x, y, lo, hi, width=20e-3, bw=0.5e-3):
    x = x[(x >= lo) & (x < hi)]; y = y[(y >= lo) & (y < hi)]
    wb = int(width * fs); edges = np.arange(-wb, wb + 1, int(bw * fs))
    c = np.zeros(edges.size - 1)
    j0 = np.searchsorted(y, x - wb); j1 = np.searchsorted(y, x + wb)
    d = np.concatenate([y[a:b] - xi for xi, a, b in zip(x, j0, j1)]) if x.size else np.array([])
    c, _ = np.histogram(d, edges)
    lag = (edges[:-1] + edges[1:]) / 2 / fs * 1e3
    return lag, c, x.size, y.size
def isi_v(t, ref=1.5e-3):
    d = np.diff(np.sort(t)); return float(np.mean(d < ref * fs)) if d.size else np.nan
for tt, a, b, note in PAIRS:
    lo = max(tr[a][0], tr[b][0]); hi = min(tr[a][-1], tr[b][-1])
    lag, c, na, nb = ccg(tr[a], tr[b], lo, hi)
    near = c[np.abs(lag) < 1.5].mean(); base = c[(np.abs(lag) > 10)].mean()
    ta = tr[a][(tr[a] >= lo) & (tr[a] < hi)]; tb = tr[b][(tr[b] >= lo) & (tr[b] < hi)]
    print(f"{tt} {a:>5} x {b:<5} {note:<28} overlap {(hi-lo)/fs/3600:5.1f} h  ccg |lag|<1.5ms / |lag|>10ms = {near/base:5.2f}   "
          f"isi<1.5ms: {isi_v(ta):.4f}, {isi_v(tb):.4f}, merged {isi_v(np.r_[ta, tb]):.4f}")
