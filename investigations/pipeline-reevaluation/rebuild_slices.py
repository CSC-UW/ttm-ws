"""How many of a finished carry's template rebuilds would still have enough spikes if each window's rebuild saw
only k 1-min blocks (centred in k equal parts of the window).

Replays the rebuild's selection from the saved accepted spikes: >= 100 accepted; the unit's lead spikes outside
laser pulses (+ 100 ms), outside its tetrode's bad periods and inside the window's edges, >= 50; capped at 500.
The full window is checked against the carry's saved n_used. Assumes a slice admits the spikes the full window
admitted in those minutes.
~/projects/ttm-ws/.venv/bin/python rebuild_slices.py RUN PULSES.csv BAD_PERIODS.csv N_FRAMES [FS]"""
import sys

import numpy as np

import ttm.carry as cr

run, pulses_csv, bad_csv, n_frames = sys.argv[1], sys.argv[2], sys.argv[3], int(sys.argv[4])
fs = float(sys.argv[5]) if len(sys.argv) > 5 else 30000.0
P = cr.CarryParams()
win = int(P.window_s * fs)
lead = int(P.lead_ms * 1e-3 * fs)
post = int(P.pulse_exclude_post_ms * 1e-3 * fs)
on, off = cr.read_pulses(pulses_csv, fs)
bad = cr.read_bad_periods(bad_csv, fs)
KS = [0, 2, 4, 6, 10, 15]


def n_used(f, a, b, bp):
    if f.size < P.rebuild_min_accepted:
        return 0
    keep = np.r_[np.inf, np.diff(f)] > lead
    keep &= ~cr.in_intervals(f, on, off + post)
    if len(bp):
        st, en = np.array(bp).T
        keep &= ~cr.in_intervals(f, st, en)
    keep &= (f - a >= P.nbefore) & (f - a + P.nafter <= b - a)
    ns = int(keep.sum())
    return min(ns, P.rebuild_max_spikes) if ns >= P.rebuild_min_selected else 0


res = {k: [] for k in KS}
units = {k: {} for k in KS}
mismatch = saved_capped = saved_rebuilt = 0
for w in range(int(np.ceil(n_frames / win))):
    a, b = w * win, min((w + 1) * win, n_frames)
    z = np.load(f"{run}/carry/spikes_w{w:02d}.npz")
    bi, bo = np.load(f"{run}/carry/bankin_w{w:02d}.npz"), np.load(f"{run}/carry/bank_w{w:02d}.npz")
    saved = dict(zip(bo["ids"].tolist(), bo["n_used"].tolist()))
    acc = z["reason"] == 0
    o = np.argsort(z["frame"][acc], kind="stable")
    fr, un = z["frame"][acc][o], z["unit"][acc][o]
    for uid, g in zip(bi["ids"].tolist(), bi["group"].tolist()):
        f, bp = fr[un == uid], bad.get(int(g), [])
        for k in KS:
            if k:
                c = a + (np.arange(k) + 0.5) * (b - a) / k
                ff = f[cr.in_intervals(f, (c - 30 * fs).astype(np.int64), (c + 30 * fs).astype(np.int64))]
            else:
                ff = f
            n = n_used(ff, a, b, bp)
            res[k].append(n)
            units[k][uid] = max(units[k].get(uid, 0), n)
        mismatch += res[0][-1] != saved.get(uid, 0)
        saved_rebuilt += saved.get(uid, 0) > 0
        saved_capped += saved.get(uid, 0) == P.rebuild_max_spikes
full = np.array(res[0])
print(f"{full.size} unit-windows; replay against saved n_used: {mismatch} mismatches")
print(f"rebuilt in the carry: {saved_rebuilt}; at the {P.rebuild_max_spikes} cap: {saved_capped}")
for k in KS[1:]:
    n = np.array(res[k])[full > 0]
    print(f"{k:2d} blocks: still rebuilt {np.mean(n > 0):.2f}, at the cap {np.mean(n == P.rebuild_max_spikes):.2f}, "
          f"units never rebuilt {sum(v == 0 for v in units[k].values())} of {len(units[k])}")
