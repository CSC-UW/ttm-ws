"""Runs of ttm-sort on SD1 itself side by side, on the binary of the first run.

Per run and tetrode: units carried and accepted spikes in millions. Per unit on the tetrodes given (default
TT2, TT14 and TT15, which had no or few live spikes): accepted spikes, rate over the whole binary, share of
intervals under 3 ms, the mean waveform's most negative sample in binary counts on its largest wire and the
spread (SD) of 300 seeded snippets there, and the resultant length of the spike phases at 20.0713 Hz in the
first 300 s (the common-mode bursts; their frequency drifts 20.067 to 20.071 Hz over SD1). Per unit of the
first run on every tetrode: the unit of each other run holding most of its spikes, the lag (-15 to 15 samples)
at which most of its spikes have a spike of that unit within 2 samples, the share of its spikes that unit holds
within 5 samples of that lag and the share of that unit's spikes it holds.
~/projects/ttm-ws/.venv/bin/python sd1_units.py RUN_DIR RUN_DIR [...] [--groups 1,13,14]"""
import os
import sys

import numpy as np
import spikeinterface as si

sys.dont_write_bytecode = True
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from score import load_carry  # noqa: E402

BURST_HZ = 20.0713
TOL = 5
COARSE = 2
SEARCH = 15

args = sys.argv[1:]
groups = [1, 13, 14]
if "--groups" in args:
    i = args.index("--groups")
    groups = [int(x) for x in args[i + 1].split(",")]
    del args[i:i + 2]
runs = args
names = [os.path.basename(r.rstrip("/")) for r in runs]
rec = si.load(f"{runs[0]}/binary")
fs = rec.get_sampling_frequency()
dur = rec.get_num_frames() / fs
chg = np.asarray(rec.get_property("group")).astype(int)
cids = np.asarray(rec.channel_ids)
ng = int(chg.max()) + 1
data = {}
for n, r in zip(names, runs):
    fr, un, rs, grp = load_carry(r, None)
    acc = rs == 0
    data[n] = (fr[acc], un[acc], grp)

print("units carried / accepted spikes (M) per tetrode")
print(f"{'run':22s}" + "".join(f"{'TT' + str(g + 1):>13s}" for g in range(ng)) + f"{'all':>13s}")
for n, (fr, un, grp) in data.items():
    cells = []
    for g in range(ng):
        us = [u for u, gg in grp.items() if gg == g]
        cells.append(f"{len(us)} / {np.isin(un, us).sum() / 1e6:.3f}")
    print(f"{n:22s}" + "".join(f"{c:>13s}" for c in cells) + f"{len(grp)} / {len(fr) / 1e6:.3f}".rjust(13))

print(f"\nunits on {', '.join('TT' + str(g + 1) for g in groups)}")
for n, (fr, un, grp) in data.items():
    for g in groups:
        for u in sorted(u for u, gg in grp.items() if gg == g):
            t = np.sort(fr[un == u])
            if len(t) < 100:
                print(f"  {n:22s} TT{g + 1} unit {u}: {len(t)} spikes")
                continue
            early = t[t < 300 * fs]
            R = np.abs(np.mean(np.exp(2j * np.pi * BURST_HZ * early / fs))) if early.size > 50 else np.nan
            pool = t[(t > 3000) & (t < rec.get_num_frames() - 3000)]
            s = np.random.default_rng(0).choice(pool, min(300, pool.size), replace=False)
            W = np.stack([rec.get_traces(start_frame=int(x) - 30, end_frame=int(x) + 60, channel_ids=cids[chg == g])
                          for x in s]).astype(float)
            m = W.mean(0)
            c = int(np.argmax(np.abs(m).max(0)))
            k = int(np.argmin(m[:, c]))
            print(f"  {n:22s} TT{g + 1} unit {u}: {len(t)} spikes ({len(t) / dur:.1f} Hz), ISI < 3 ms "
                  f"{np.mean(np.diff(t) < 3e-3 * fs):.3f}, mean peak {m[k, c]:.0f} counts on wire {c} "
                  f"(SD {W[:, k, c].std():.0f}), {BURST_HZ} Hz resultant (first 300 s) {R:.2f}")



def nearest(s, t):
    i = np.clip(np.searchsorted(s, t), 1, s.size - 1)
    return np.minimum(np.abs(s[i - 1] - t), np.abs(s[i] - t))


ref = names[0]
fr0, un0, grp0 = data[ref]
for n in names[1:]:
    fr1, un1, grp1 = data[n]
    print(f"\n{ref} units against {n}: best unit and lag, share of the {ref} unit's spikes it holds, "
          f"share of its spikes in the {ref} unit")
    o = np.argsort(fr1, kind="stable")
    f1, u1 = fr1[o], un1[o]
    for u in sorted(grp0):
        t = fr0[un0 == u]
        g = grp0[u]
        cand = [v for v, gg in grp1.items() if gg == g]
        if t.size == 0 or not cand:
            print(f"  TT{g + 1} unit {u}: {t.size} spikes, nothing to compare")
            continue
        best = None
        for v in cand:
            sv = f1[u1 == v]
            if sv.size < 2:
                continue
            L = max(range(-SEARCH, SEARCH + 1), key=lambda L: (nearest(sv, t + L) <= COARSE).sum())
            h = int((nearest(sv, t + L) <= TOL).sum())
            if best is None or h > best[1]:
                best = (v, h, L, sv.size)
        if best is None or best[1] == 0:
            print(f"  TT{g + 1} unit {u}: {t.size} spikes, none matched in {n}")
            continue
        b, h, L, nb = best
        print(f"  TT{g + 1} unit {u} ({t.size} spikes): {n} unit {b} ({nb} spikes, lag {L}) holds {h / t.size:.2f}, "
              f"{h / nb:.2f} of its spikes")
