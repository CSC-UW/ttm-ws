"""MountainSort5's seed clusters of two seed sorts compared per tetrode (spike trains, as sets of trains).
args: sort_dir_a sort_dir_b"""
import sys, pathlib, numpy as np
from ttm import carry as cr
P = cr.CarryParams()
a, b = (cr.sort_window(None, pathlib.Path(d), P) for d in sys.argv[1:3])
ga, gb = (np.asarray(s.get_property("group")).astype(int) for s in (a, b))
for g in range(16):
    ta = sorted(tuple(a.get_unit_spike_train(u)) for u in a.unit_ids[ga == g])
    tb = sorted(tuple(b.get_unit_spike_train(u)) for u in b.unit_ids[gb == g])
    print(f"TT{g+1}: clusters {len(ta)} and {len(tb)}, spikes {sum(map(len, ta))} and {sum(map(len, tb))}, identical {ta == tb}; "
          f"cluster sizes {sorted(map(len, ta))}")
