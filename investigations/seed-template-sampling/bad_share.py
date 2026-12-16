"""Share of a re-seed cluster's spikes inside its tetrode's bad periods, as the run read them (its re-seed sort,
loaded as reseed_diff.py loads it). args: run_dir drop window cluster ... (cluster ids as reseed_diff.py prints)"""
import sys, json, pathlib, dataclasses, numpy as np
from ttm import carry as cr
run, drop, w = pathlib.Path(sys.argv[1]), sys.argv[2].split(","), int(sys.argv[3])
bad = cr.read_bad_periods(json.loads((run / "carry_params.json").read_text())["inputs"]["bad_periods"], 30000.0)
plain = cr.open_sorting_recording(run / "binary", drop)
win = int(cr.CarryParams().window_s * plain.get_sampling_frequency())
a, b = w * win, min((w + 1) * win, plain.get_num_frames())
win_p = plain.frame_slice(a, b); win_p.reset_times()
params = dataclasses.replace(cr.CarryParams(), seed_cut_bad_periods=False)
rs = cr.sort_window(win_p, run / "reseed_sorts" / f"reseed_w{w}", params, bad_periods=cr.window_bad_periods(bad, a, b))
grp = dict(zip(rs.unit_ids, np.asarray(rs.get_property("group")).astype(int)))
for cu in map(int, sys.argv[4:]):
    t = rs.get_unit_spike_train(cu) + a
    iv = np.asarray(bad.get(grp[cu], []), dtype=np.int64).reshape(-1, 2)
    inside = np.zeros(t.size, bool)
    for s, e in iv:
        inside |= (t >= s) & (t < e)
    tot = sum(max(0, min(e, b) - max(s, a)) for s, e in iv) / 30000
    print(f"w{w} TT{grp[cu] + 1} cluster {cu}: {t.size} spikes, {inside.sum()} ({inside.mean():.1%}) inside the tetrode's "
          f"bad periods, which cover {tot:.0f} s of the window")
