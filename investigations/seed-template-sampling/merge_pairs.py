"""Shift-cosines of seed clusters (pairs of MountainSort5 unit ids, with spike counts) on given tetrodes, as the
seed's merge step computes them (templates of every cluster passing the floors, in one call), with 500 random
spikes and with every spike. args: run_dir (its binary and carry_params.json) sort_dir tetrodes (e.g. 4,5,11)
[min_cos, default 0.9]"""
import sys, json, pathlib, numpy as np
from ttm import carry as cr
from ttm.tracking import cosine_from_templates
run, sort_dir = pathlib.Path(sys.argv[1]), pathlib.Path(sys.argv[2])
groups = [int(t) - 1 for t in sys.argv[3].split(",")]
cmin = float(sys.argv[4]) if len(sys.argv) > 4 else 0.9
P = cr.CarryParams()
rec = cr.open_sorting_recording(run / "binary")
fs = rec.get_sampling_frequency(); b = int(P.window_s * fs); win = rec.frame_slice(0, b); win.reset_times()
bad = cr.read_bad_periods(json.loads((run / "carry_params.json").read_text())["inputs"]["bad_periods"], fs)
ref0 = cr.sort_window(None, sort_dir, P, bad_periods=cr.window_bad_periods(bad, 0, b))
noise = cr._seed_noise(win, P, bad, 0, b, 16)
rg = np.asarray(win.get_property("group")).astype(int)
for ms in (500, None):
    _, snr = cr.unit_templates(ref0, win, noise=noise, max_spikes=ms)
    nsp = np.array([len(ref0.get_unit_spike_train(u)) for u in ref0.unit_ids])
    conf = ref0.select_units(np.asarray(ref0.unit_ids)[(snr >= P.seed_min_snr) & (nsp >= P.seed_min_spikes)])
    d, _ = cr.unit_templates(conf, win, with_snr=False, max_spikes=ms)
    g = np.asarray(conf.get_property("group")).astype(int)
    ids = np.asarray(conf.unit_ids)
    print(f"max_spikes={ms}")
    for grp in groups:
        idx = np.flatnonzero(g == grp)
        ch = rg == grp
        out = [(ids[i], ids[j], cosine_from_templates(d[i][:, ch], d[j][:, ch], max_shift_samples=P.max_shift_samples))
               for k, i in enumerate(idx) for j in idx[k + 1:]]
        n = {int(u): len(conf.get_unit_spike_train(u)) for u in ids[idx]}
        pairs = [(int(i), int(j), round(float(c), 4)) for i, j, c in sorted(out, key=lambda p: -p[2]) if c >= cmin]
        print(f"  TT{grp + 1}: {len(idx)} clusters {n}; pairs at {cmin} or more {pairs}")
