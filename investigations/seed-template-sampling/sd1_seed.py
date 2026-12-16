"""Seed bank of TTM-003-SD1 with its bad periods cut out of the seed sort, as run at 2114195, when the templates
were the mean of 500 random spikes (CarryParams() then); with the library of f92c627 or later the same call takes every
spike unless template_max_spikes=500 is given. Makes the seed sort used by rebuild_seed.py. args: run_dir out_dir drop"""
import sys, json, pathlib, numpy as np
from ttm import carry as cr
run, out, drop = pathlib.Path(sys.argv[1]), pathlib.Path(sys.argv[2]), sys.argv[3].split(",")
info = json.loads((run / "carry_params.json").read_text())["inputs"]
rec = cr.open_sorting_recording(run / "binary", drop)
fs = rec.get_sampling_frequency()
bad = cr.read_bad_periods(info["bad_periods"], fs)
params = cr.CarryParams()
new = cr.seed_bank(rec, out / "seed_sort", params, bad_periods=bad)
new.save(out / "bank0_cut.npz")
old = cr.Bank.load(run / "bank0.npz")
for g in sorted(set(old.group) | set(new.group)):
    to, tn = old.T[old.group == g], new.T[new.group == g]
    same = to.shape == tn.shape and np.array_equal(to, tn)
    diff = float(np.abs(to - tn).max()) if to.shape == tn.shape else np.nan
    print(f"group {g}: old {len(to)} units, new {len(tn)}, identical {same}, max abs diff {diff}")
