"""Where each IMU sample falls in the 20.07 Hz burst train, for samples that repeat the previous quaternion and
for the others.

Bursts are found as in clean.py (7 to 8.6 kHz power summed over channels, smoothed over 1 ms, above the
block's median plus 10 MAD, 30 ms apart) on DETECTION, a binary or the raw store, in 60 s blocks. Each IMU
sample's session time (ttm.imu: the counter line fitted to the timestamps) is put in frames, and its lag after
the last burst peak, in frames, is binned for `stale` and other samples.
~/projects/ttm-ws/.venv/bin/python bursts_vs_imu.py DETECTION IMU_STORE OUT_PREFIX [--drop CH ...] [--hours H]
    [--bursts NPY]
Writes OUT_PREFIX_lags.csv (lag bin, stale and other counts); --bursts saves the peak frames."""
import argparse
from concurrent.futures import ProcessPoolExecutor

import numpy as np
import pandas as pd
import xarray as xr

import clean as cl

BLOCK = 1_800_000
MARGIN = 3000
_G = {}


def _init(det, drop):
    import spikeinterface as si

    r = si.read_zarr(det) if det.endswith(".zarr") else si.load(det)
    if drop:
        r = r.remove_channels([c for c in r.channel_ids if str(c) in set(drop)])
    _G["r"] = r


def _block(b0):
    r = _G["r"]
    a = max(0, b0 - MARGIN)
    e = min(r.get_num_frames(), b0 + BLOCK + MARGIN)
    x = r.get_traces(start_frame=a, end_frame=e).astype(np.float32)
    pk = cl.detect_bursts(x, lo=0, hi=len(x)) + a
    return pk[(pk >= b0) & (pk < b0 + BLOCK)]


def main(a):
    import spikeinterface as si

    r = si.read_zarr(a.detection) if a.detection.endswith(".zarr") else si.load(a.detection)
    n = r.get_num_frames() if a.hours is None else min(r.get_num_frames(), int(a.hours * 3600 * cl.FS))
    with ProcessPoolExecutor(a.workers, initializer=_init, initargs=(a.detection, a.drop)) as ex:
        peaks = np.concatenate(list(ex.map(_block, range(0, n, BLOCK))))
    if a.bursts:
        np.save(a.bursts, peaks)
    d = np.diff(peaks)
    print(f"{peaks.size} bursts; intervals {np.percentile(d, [0.1, 50, 99.9]).round(1)} frames")
    ds = xr.open_zarr(a.imu)
    t = ds["time"].values
    stale = ds["stale"].values.astype(bool)
    f = t * cl.FS
    keep = (f > peaks[0]) & (f < peaks[-1]) & (f < n)
    f, stale = f[keep], stale[keep]
    i = np.searchsorted(peaks, f) - 1
    ok = d[i] < 1600
    lag = (f - peaks[i])[ok]
    stale = stale[ok]
    bins = np.arange(0, 1600, 10)
    hs, _ = np.histogram(lag[stale], bins)
    ho, _ = np.histogram(lag[~stale], bins)
    pd.DataFrame({"lag_frames": bins[:-1], "stale": hs, "other": ho}).to_csv(f"{a.out}_lags.csv", index=False)
    print(f"{stale.sum()} stale of {stale.size} IMU samples in burst cycles under 1600 frames")
    top = np.argsort(hs)[::-1][:8]
    for j in sorted(top):
        print(f"  lag {bins[j]}-{bins[j] + 10}: stale {hs[j]}, other {ho[j]}, stale share {hs[j] / max(1, hs[j] + ho[j]):.3f}")


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("detection"); ap.add_argument("imu"); ap.add_argument("out")
    ap.add_argument("--drop", nargs="*", default=[]); ap.add_argument("--hours", type=float, default=None)
    ap.add_argument("--workers", type=int, default=12)
    ap.add_argument("--bursts", default=None)
    main(ap.parse_args())
