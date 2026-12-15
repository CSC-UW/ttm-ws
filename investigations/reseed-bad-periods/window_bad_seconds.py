"""Seconds of bad periods per tetrode (TT = group + 1) in the seed window and each re-seed window of a run.
args: run_dir [run_dir ...]"""
import sys, re, json, pathlib
from ttm import carry as cr
for run in map(pathlib.Path, sys.argv[1:]):
    info = json.loads((run / "carry_params.json").read_text())
    fs, win = 30000.0, int(cr.CarryParams(**cr._params_dict(info["params"])).window_s * 30000.0)
    bad = cr.read_bad_periods(info["inputs"]["bad_periods"], fs) if info["inputs"]["bad_periods"] != "None" else {}
    windows = [0] + [int(w) for w in re.findall(r"reseed after window (\d+):", (run / "ttm-sort.log").read_text())]
    print(run)
    for w in sorted(set(windows)):
        wb = cr.window_bad_periods(bad, w * win, (w + 1) * win)
        secs = {f"TT{g + 1}": round(sum(e - s for s, e in iv) / fs, 1) for g, iv in sorted(wb.items())}
        print(f"  window {w}{' (seed)' if w == 0 else ''}: {secs if secs else 'none'}")
