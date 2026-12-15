"""Rebuild one carry window of a deleted int16 binary, the way ttm-sort's binary stage made it.
args: subject experiment window_index out_folder"""
import sys, pathlib, time, numpy as np, spikeinterface as si
from ttm.cli._common import add_experiment_args, experiment_from_args
from ttm.cli.sort import _periodic_signals
from ttm.sorting import bad_channel_ids, preprocess_for_sorting, quantize_int16
from ttm import carry as cr
from ttm.periodic_subtraction import PeriodicSubtractionRecording, SubtractionParams
import argparse
subj, expn, w, out = sys.argv[1], sys.argv[2], int(sys.argv[3]), pathlib.Path(sys.argv[4]); nwin = int(sys.argv[5]) if len(sys.argv) > 5 else 1
p = argparse.ArgumentParser(); add_experiment_args(p)
exp = experiment_from_args(p.parse_args(["--subject", subj, "--experiment", expn]))
run = exp.sorting_dir("main", subdir="sortings_carry")
store = si.read_zarr(str(exp.store_path()))
drop = bad_channel_ids(store, exp.badChannels, exp.badTetrodes)
print("drop", drop)
store.reset_times()
raw = store.remove_channels(drop) if drop else store
z = np.load(run / "wire_timing.npz")
assert list(z["channel_ids"]) == [str(c) for c in raw.channel_ids]
timing = {k: z[k] for k in z.files if k != "channel_ids"}
pp = preprocess_for_sorting(raw, wire_timing=timing, freq_max=6000.0)
signals = [s for s in _periodic_signals(exp) if s.subtractable]
fs = pp.get_sampling_frequency()
bad = cr.read_bad_periods(exp.bad_periods_dir / "bad_periods.csv", fs)
sub = PeriodicSubtractionRecording(pp, raw, signals, bad_periods=bad, params=SubtractionParams(),
                                   stats_dir=out.parent / (out.name + "_subtraction_blocks"))
rec = quantize_int16(sub)
W = int(1800 * fs)
a, b = w * W, min((w + nwin) * W, rec.get_num_frames())
win = rec.frame_slice(a, b)
t0 = time.time()
win.save(format="binary", folder=str(out), dtype="int16", n_jobs=30, chunk_size=sub.block_frames, progress_bar=False, overwrite=True)
print(f"window {w} frames {a}:{b} -> {out} in {(time.time()-t0)/60:.1f} min")
