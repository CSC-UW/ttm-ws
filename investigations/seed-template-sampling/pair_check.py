"""Units of one tetrode in a run: template shift-cosines (analyzer templates) between the given units, and each
pair's cross-correlogram in 0.25 ms bins from -5 to 5 ms (all spikes; counts of the second unit's spikes at each
lag from the first's), with each unit's spikes before and after an hour mark.
args: run_dir hour_mark unit unit ..."""
import sys, itertools, numpy as np, spikeinterface.full as si
from ttm.tracking import cosine_from_templates
run, mark, units = sys.argv[1], float(sys.argv[2]), [int(u) for u in sys.argv[3:]]
az = si.load_sorting_analyzer(f"{run}/analyzer.zarr", load_extensions=False)
T, ids, s, fs = az.get_extension("templates").get_data(), list(az.unit_ids), az.sorting, 30000.0
for u in units:
    t = s.get_unit_spike_train(u)
    print(f"unit {u}: {t.size} spikes, {np.sum(t < mark * 3600 * fs)} before {mark} h and {np.sum(t >= mark * 3600 * fs)} after")
edges = np.arange(-5, 5.001, 0.25)
for a, b in itertools.combinations(units, 2):
    c = cosine_from_templates(T[ids.index(a)], T[ids.index(b)], max_shift_samples=10)
    ta, tb = s.get_unit_spike_train(a), s.get_unit_spike_train(b)
    w = int(0.005 * fs)
    j0, j1 = np.searchsorted(tb, ta - w), np.searchsorted(tb, ta + w + 1)
    d = np.concatenate([tb[x:y] - t for t, x, y in zip(ta, j0, j1)]) / fs * 1000
    h, _ = np.histogram(d, edges)
    print(f"{a} x {b}: cosine {c:.3f}; CCG {h.tolist()}")
