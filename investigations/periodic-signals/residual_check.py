"""What each cleaning leaves of the bursts over the first minutes of a session: per tetrode, the rms
in windows around each burst (2 ms before to 3.3 ms after its power peak, found on the raw store)
over the rms in the same windows half a burst period later, for `main/binary`, CLEANED_BINARY
(clean_binary.py) and ttm.periodic_subtraction applied to `main`'s preprocessing with the
experiment's bad periods, rounded to counts.
~/projects/ttm-ws/.venv/bin/python residual_check.py EXPERIMENT CLEANED_BINARY OUT_CSV [--minutes 3]"""
import argparse

import numpy as np
import pandas as pd
import spikeinterface as si
from _session import session
from ttm import carry as cr
from ttm import periodic_subtraction as ps


def main(a):
    exp, raw, pp, signals = session(a.experiment)
    fs = pp.get_sampling_frequency()
    bad = cr.read_bad_periods(exp.bad_periods_dir / "bad_periods.csv", fs)
    sub = ps.PeriodicSubtractionRecording(pp, raw, signals, bad_periods=bad)
    n = int(a.minutes * 60 * fs) // sub.block_frames * sub.block_frames
    run = exp.sorting_dir("main", subdir="sortings_carry")
    traces = {"main": si.load(run / "binary").get_traces(start_frame=0, end_frame=n, return_in_uV=False),
              "clean_binary": si.load(a.cleaned).get_traces(start_frame=0, end_frame=n, return_in_uV=False),
              "library": np.clip(np.round(sub.get_traces(start_frame=0, end_frame=n)), -32768, 32767)}
    bur = next(s for s in signals if s.carrier_hz is not None)
    det = raw.get_traces(start_frame=0, end_frame=n).astype(np.float32)
    pk, _ = ps.burst_peaks(ps.band_power(det, bur.carrier_hz, fs), fs, ps.SubtractionParams(), 2000, n - 2000)
    win = np.arange(-60, 100)
    half = round(fs / np.mean(bur.freq_hz) / 2)
    inb, mid = pk[:, None] + win, (pk + half)[:, None] + win
    mid = mid[mid[:, -1] < n]
    groups = np.asarray(pp.get_property("group")).astype(int)
    rows = []
    for g in np.unique(groups):
        c = groups == g
        row = {"tetrode": f"TT{g + 1}"}
        for k, v in traces.items():
            v = v[:, c].astype(np.float32)
            row[f"{k}_ratio"] = float(np.sqrt((v[inb] ** 2).mean() / (v[mid] ** 2).mean()))
        rows.append(row)
    df = pd.DataFrame(rows)
    df.to_csv(a.out, index=False)
    print(f"{pk.size} bursts in {n / fs:.0f} s"); print(df.round(4).to_string(index=False))


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("experiment"); ap.add_argument("cleaned"); ap.add_argument("out")
    ap.add_argument("--minutes", type=float, default=3.0)
    main(ap.parse_args())
