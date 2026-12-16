"""Shift-cosines (pairs of MountainSort5 unit ids) of TT10's seed clusters in TTM-003-48H-2 as the seed's merge step computes them (templates of
every cluster passing the floors, in one call), with 500 random spikes (the main run's draw) and with every spike;
and with 500 over TT10's clusters alone (another draw)."""
import json, pathlib, numpy as np
from ttm import carry as cr
from ttm.tracking import cosine_from_templates
run = pathlib.Path("/nvme/neuropixels/tetrode_data/2026-11-03_09-01-38/sortings_carry/main")
P = cr.CarryParams()
rec = cr.open_sorting_recording(run / "binary", ["A1_CH22"])
fs = rec.get_sampling_frequency(); b = int(P.window_s * fs); win = rec.frame_slice(0, b); win.reset_times()
ref0 = cr.sort_window(None, run / "seed_sort", P)
bad = cr.read_bad_periods(json.loads((run / "carry_params.json").read_text())["inputs"]["bad_periods"], fs)
noise = cr._seed_noise(win, P, bad, 0, b, 16)
ch = np.flatnonzero(np.asarray(win.get_property("group")).astype(int) == 9)


def pairs(sorting, ms):
    d, _ = cr.unit_templates(sorting, win, with_snr=False, max_spikes=ms)
    idx = np.flatnonzero(np.asarray(sorting.get_property("group")).astype(int) == 9)
    ids = np.asarray(sorting.unit_ids)[idx]
    out = [(ids[i], ids[j], cosine_from_templates(d[idx[i]][:, ch], d[idx[j]][:, ch], max_shift_samples=10))
           for i in range(len(idx)) for j in range(i + 1, len(idx))]
    return [(int(i), int(j), round(float(c), 5)) for i, j, c in sorted(out, key=lambda p: -p[2]) if c >= 0.94]


for ms in (500, None):
    _, snr = cr.unit_templates(ref0, win, noise=noise, max_spikes=ms)
    nsp = np.array([len(ref0.get_unit_spike_train(u)) for u in ref0.unit_ids])
    conf = ref0.select_units(np.asarray(ref0.unit_ids)[(snr >= P.seed_min_snr) & (nsp >= P.seed_min_spikes)])
    print(f"max_spikes={ms}, all units passing the floors: TT10 pairs at 0.94 or more {pairs(conf, ms)}")
g = np.asarray(ref0.get_property("group")).astype(int)
print(f"max_spikes=500, TT10's clusters alone: {pairs(ref0.select_units(ref0.unit_ids[g == 9]), 500)}")
