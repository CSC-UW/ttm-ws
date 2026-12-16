"""Seed bank of a run's window 0 rebuilt from an existing seed sort (MountainSort5 is not rerun) with ttm.carry at
the commit of this study. args: run_dir sort_dir cut(0/1) drop out.npz [template_max_spikes, default every spike]"""
import sys, json, time, pathlib, resource, dataclasses
from ttm import carry as cr
run, sort_dir, cut, drop, out = pathlib.Path(sys.argv[1]), pathlib.Path(sys.argv[2]), sys.argv[3] == "1", sys.argv[4].split(","), sys.argv[5]
info = json.loads((run / "carry_params.json").read_text())["inputs"]
rec = cr.open_sorting_recording(run / "binary", drop)
bad = cr.read_bad_periods(info["bad_periods"], rec.get_sampling_frequency())
params = dataclasses.replace(cr.CarryParams(), seed_cut_bad_periods=cut, **({"template_max_spikes": int(sys.argv[6])} if len(sys.argv) > 6 else {}))
t0 = time.time()
cr.seed_bank(rec, sort_dir, params, bad_periods=bad).save(out)
print(f"{out}: {time.time() - t0:.0f} s, max RSS {resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1e6:.1f} GB")
