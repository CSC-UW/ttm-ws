"""For each tetrode with bad periods in a re-seed window: the clean-data noise after MountainSort5's whitening
estimated on the window as is (A), masked (B) and with the bad periods cut out (D), and how far the masked window's
whitening matrix is from the one as is (largest entry difference over the largest entry).
args: run_dir window_binary window_index"""
import sys, json, pathlib, numpy as np
import spikeinterface as si
import spikeinterface.preprocessing as spre
from spikeinterface.core.recording_tools import get_random_data_chunks
from ttm import carry as cr
from ttm.bad_periods import MaskedPeriodsRecording
run, wbin, w = pathlib.Path(sys.argv[1]), sys.argv[2], int(sys.argv[3])
params = cr.CarryParams()
info = json.loads((run / "carry_params.json").read_text())["inputs"]
plain = cr.open_sorting_recording(wbin); fs = plain.get_sampling_frequency()
win = int(params.window_s * fs)
if plain.get_num_frames() > win:
    a, b = w * win, min((w + 1) * win, plain.get_num_frames()); plain = plain.frame_slice(a, b); plain.reset_times()
else:
    a, b = w * win, w * win + plain.get_num_frames()
groups = np.asarray(plain.get_property("group")).astype(int)
wbad = cr.window_bad_periods(cr.read_bad_periods(info["bad_periods"], fs), a, b)
noise_p = cr.channel_noise(plain, wbad, chunk_s=0.5)
periods = [(s, e, np.flatnonzero(groups == g).tolist()) for g, iv in wbad.items() for s, e in iv]
masked = MaskedPeriodsRecording(plain, periods, mode="noise", noise_levels=noise_p, seed=0)
rng = np.random.default_rng(1)
for g, iv in sorted(wbad.items()):
    chans = [c for c, gg in zip(plain.channel_ids, groups) if gg == g]
    ra, rb = plain.select_channels(chans), masked.select_channels(chans)
    wa, wb = spre.whiten(ra, dtype="float32", seed=params.whitening_seed), spre.whiten(rb, dtype="float32", seed=params.whitening_seed)
    n = ra.get_num_frames()
    clean = []
    while len(clean) < 30:
        s = int(rng.integers(0, n - 30000))
        if not any(s < e and s + 30000 > bs for bs, e in iv):
            clean.append(s)
    def sd(r):
        x = np.concatenate([r.get_traces(start_frame=s, end_frame=s + 30000) for s in clean])
        return np.median(np.median(np.abs(x - np.median(x, 0)), 0) / 0.6745)
    st = cr.clean_stretches(n, iv)
    wd = spre.whiten(si.concatenate_recordings([ra.frame_slice(int(x), int(y)) for x, y in st]), dtype="float32",
                     seed=params.whitening_seed)
    M = wd._kwargs.get("M")
    sdd = sd(spre.whiten(ra, dtype="float32", W=np.asarray(wd._kwargs["W"]), M=None if M is None else np.asarray(M)))
    bad_s = sum(e - s for s, e in iv) / fs
    Wa, Wb = np.asarray(wa._kwargs["W"]), np.asarray(wb._kwargs["W"])
    print(f"group {g}: {bad_s:5.0f} s bad; clean-data noise after whitening: as is {sd(wa):.3f}, masked {sd(wb):.3f}, "
          f"cut out {sdd:.3f}; masked W vs as is: {np.abs(Wa - Wb).max() / np.abs(Wa).max():.4f}")
