"""What ttm.periodic_subtraction does to TTM-001-48H's 9.88 Hz train, in 60 s blocks.

Args: window before and after the burst peak (ms), then the blocks' start times (h).

The sorting traces here are 300 to 6000 Hz with the global median of all channels (ttm-sort uses
the aligned median) and the detection traces are the raw store. Each block is run through
subtract_block twice, with the 300-sample clock cycle only and with the train added as a burst
signal (freqHz 9.87 to 9.885, carrierHz 7000 to 9500). The events measured are the train's peaks
of 7 to 9.5 kHz power on the raw store, smoothed over 0.25 ms. For each block it prints:

- the bursts the subtraction found and subtracted;
- after the clock only and after the clock and the train, each channel's energy within 0.5 ms of
  the events over the same 1 ms 50 ms later, and the peak to peak of its mean over the events, in
  noise sd (median absolute deviation);
- the spans the train's subtraction changed: how many, how long, where they start relative to
  the nearest event, and how many lie more than 10 ms from every event;
- the largest |mean| over channels in 0.5 ms bins from 5 ms before to 5 ms after the events
  (the noise of a mean over 590 events is about 0.04 sd per sample);
- the clock cycle's peak to peak before and after its subtraction.
"""
import pathlib
import sys

import numpy as np
import spikeinterface as si
import spikeinterface.preprocessing as spre

from ttm.periodic import PeriodicSignal
from ttm.periodic_subtraction import (
    SubtractionParams,
    band_power,
    burst_peaks,
    clock_mean,
    subtract_block,
    train_neighbours,
)
from ttm.subject import Experiment, Subject

SUBJ = pathlib.Path(__file__).resolve().parents[1]
W0, W1 = float(sys.argv[1]), float(sys.argv[2])
HOURS = [float(x) for x in sys.argv[3:]]
FREQ, CARRIER = (9.87, 9.885), (7000.0, 9500.0)

exp = Experiment.from_toml(SUBJ / "experiments/TTM-001-48H.toml", subject=Subject.from_toml(SUBJ / "subject.toml"))
store = si.read_zarr(str(exp.store_path()))
store.reset_times()
fs = store.get_sampling_frequency()
groups = np.asarray(store.get_property("group")).astype(int)
cid = np.asarray(store.channel_ids).astype(str)
bp = spre.bandpass_filter(store, freq_min=300, freq_max=6000, dtype="float32")
cmr = spre.common_reference(bp, reference="global", operator="median", dtype="float32")
clock = PeriodicSignal(name="clock100", period_samples=300)
train = PeriodicSignal(name="train", freq_hz=FREQ, carrier_hz=CARRIER, window_ms=(W0, W1))
P = SubtractionParams()
M = int(P.margin_s * fs)
H = int(0.5e-3 * fs)
WIDE = int(5e-3 * fs)
print(f"{exp.experiment}: window {W0} ms before, {W1} ms after; {store.get_num_channels()} channels")


def top3(v):
    return ", ".join(f"{cid[k]} {v[k]:.2f}" for k in np.argsort(v)[::-1][:3])


for t_h in HOURS:
    a = int(t_h * 3600 * fs)
    n = int(60 * fs)
    x = cmr.get_traces(start_frame=a - M, end_frame=a + n + M).astype(np.float32)
    det = store.get_traces(start_frame=a - M, end_frame=a + n + M).astype(np.float32)
    y_c, _ = subtract_block(x, None, a - M, groups, [clock], fs, P)
    y_b, st = subtract_block(x, det, a - M, groups, [clock, train], fs, P, count=(M, M + n))
    pw = band_power(det, CARRIER, fs)
    pk, _ = burst_peaks(pw, fs, SubtractionParams(detect_smooth_ms=0.25), 1, len(pw) - 1)
    prev, nxt = train_neighbours(pk, fs, FREQ, 2.0)
    ev_all = pk[prev | nxt]
    ev = ev_all[(ev_all >= M + WIDE) & (ev_all < M + n - int(0.06 * fs))]
    sl = slice(M, M + n)
    mad = np.median(np.abs(y_c[sl] - np.median(y_c[sl], 0)), 0) / 0.6745
    s = st["train"]
    print(f"t = {t_h:g} h: the subtraction found {s['found']} bursts, subtracted {s['subtracted']}, "
          f"left {s['tetrodes_kept']} tetrodes as they were; {len(ev)} events measured")
    idx = ev[:, None] + np.arange(-H, H + 1)[None]
    ctl = idx + int(0.05 * fs)
    for name, y in [("clock only", y_c), ("clock and train", y_b)]:
        e = (y[idx] ** 2).mean((0, 1)) / (y[ctl] ** 2).mean((0, 1))
        m = y[idx].mean(0)
        p2p = (m.max(0) - m.min(0)) / mad
        print(f"  {name}: energy ratio median {np.median(e):.3f}, max {e.max():.3f} ({top3(e)}); "
              f"mean peak to peak median {np.median(p2p):.2f}, max {p2p.max():.2f} sd ({top3(p2p)})")
    changed = np.abs(y_b - y_c).max(1) > 1e-3
    runs = np.flatnonzero(np.diff(np.r_[0, changed.astype(int), 0])).reshape(-1, 2)
    length = (runs[:, 1] - runs[:, 0]) / fs * 1e3
    near = np.array([r0 - ev_all[np.abs(ev_all - r0).argmin()] for r0 in runs[:, 0]]) / fs * 1e3
    peak = np.array([(np.abs(y_b[r0:r1] - y_c[r0:r1]) / mad).max() for r0, r1 in runs])
    print(f"  changed by the train's subtraction: {len(runs)} spans of {length.min():.2f} to {length.max():.2f} ms, "
          f"starting {near.min():.2f} to {near.max():.2f} ms from the nearest event, "
          f"{int((np.abs(near) > 10).sum())} more than 10 ms from every event; "
          f"largest change {peak.max():.2f} sd")
    wm = y_c[ev[:, None] + np.arange(-WIDE, WIDE + 1)[None]].mean(0) / mad
    tt = np.arange(-WIDE, WIDE + 1) / fs * 1e3
    a_max = np.abs(wm).max(1)
    bins = np.arange(-5, 5, 0.5)
    print("  largest |mean| over channels (sd), clock only, 0.5 ms bins from -5 ms: "
          + " ".join(f"{a_max[(tt >= lo) & (tt < lo + 0.5)].max():.2f}" for lo in bins))
    cb, ca = clock_mean(x[sl], a, 300), clock_mean(y_c[sl], a, 300)
    pb, pa = (cb.max(0) - cb.min(0)) / mad, (ca.max(0) - ca.min(0)) / mad
    print(f"  clock cycle peak to peak before: median {np.median(pb):.2f}, max {pb.max():.2f} sd ({top3(pb)}); "
          f"after: max {pa.max():.3f} sd", flush=True)
