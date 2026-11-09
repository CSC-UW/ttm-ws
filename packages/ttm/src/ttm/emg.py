"""Synthetic EMG from a converted 30 kHz tetrode store.

Both estimators of ``ecephys.xrsig.synthetic_emg`` (backed by ``emg_from_lfp``)
are computed on the same 1500 Hz decimation of a few single channels, one per
tetrode named by the caller (the experiment manifest's ``emgTetrodes``):
``per_window`` (exact per-window mean pairwise Pearson correlation) and
``global`` (amplitude-weighted global normalisation). Each tetrode contributes
its first channel not named as bad. Each Open Ephys experiment is processed on
its own and the results concatenated, so the wall-clock gap between experiments
survives on the session timeline.
"""

from __future__ import annotations

import pathlib
import time

import dask.array as da
import numpy as np
import pandas as pd
import spikeinterface as si
import xarray as xr
import zarr
from ecephys.xrsig import core as xrsig

DECIM_Q = 20  # 30 kHz -> 1500 Hz, the most decimation synthetic_emg allows
EMG_TARGET_SF = 20  # synthetic_emg default output rate


def _segment_uv(zg, gains, col_idx, start_sample, end_sample, fs):
    traces = da.from_zarr(zg["traces_seg0"])
    seg = traces[start_sample:end_sample][:, col_idx]
    seg_uv = seg.astype("float32") * gains[col_idx].astype("float32")
    return xr.DataArray(seg_uv, dims=("time", "channel"), attrs={"fs": fs, "units": "microvolts"})


def segment_emgs(seg_uv: xr.DataArray, t_start: float, t_end: float) -> xr.Dataset:
    """Decimate once, then compute both EMG methods on a session-time axis."""
    t0 = time.perf_counter()
    dec = xrsig.decimate_timeseries(seg_uv, q=DECIM_Q).load()
    dec = dec.assign_coords(time=np.linspace(t_start, t_end, dec.sizes["time"]))
    print(f"  decimated -> {dec.attrs['fs']:.0f} Hz, {dec.sizes['time']} samples "
          f"({dec.sizes['time'] / dec.attrs['fs'] / 3600:.2f} h) in {time.perf_counter() - t0:.1f}s")
    t0 = time.perf_counter()
    ds = xrsig.synthetic_emg(dec)
    print(f"  emg (both) -> {ds.sizes['time']} samples in {time.perf_counter() - t0:.1f}s")
    return ds


def emg_channels(recording, tetrodes, bad_channels=()) -> np.ndarray:
    """Column of each tetrode's first channel in ``recording`` that is not in ``bad_channels``."""
    if not tetrodes:
        raise ValueError("no EMG tetrodes given")
    from ttm.sorting import bad_channel_ids

    tetrode = np.asarray(recording.get_property("tetrode")).astype(str)
    bad = set(bad_channel_ids(recording, bad_channels, missing="ignore"))
    ids = np.asarray(recording.channel_ids)
    cols = []
    for tt in tetrodes:
        ok = [j for j in np.flatnonzero(tetrode == str(tt)) if ids[j] not in bad]
        if not ok:
            raise ValueError(f"tetrode {tt} has no channel in the recording that is not bad")
        cols.append(int(ok[0]))
    return np.asarray(cols)


def synthetic_emg_from_store(
    store: str | pathlib.Path,
    slice_table: pd.DataFrame,
    *,
    tetrodes: tuple[str, ...],
    bad_channels: tuple[str, ...] = (),
    window: tuple[float, float] | None = None,
) -> xr.Dataset:
    """Both synthetic-EMG estimators for a whole session, or for one window.

    One channel per tetrode in ``tetrodes``: its first not in ``bad_channels``. The result's
    ``tetrodes`` and ``channels`` attributes name them. ``window=(start_s, duration_s)``
    restricts the computation to that span of the first segment (for a quick validation run);
    ``None`` processes every segment of ``slice_table`` and concatenates them.
    """
    store = pathlib.Path(store)
    rec = si.read_zarr(str(store))
    fs = float(rec.sampling_frequency)
    gains = np.asarray(rec.get_property("gain_to_uV"))
    col_idx = emg_channels(rec, tetrodes, bad_channels)
    channels = [str(c) for c in np.asarray(rec.channel_ids)[col_idx]]
    print(f"channels (tetrodes {list(tetrodes)}): {channels}")
    zg = zarr.open(str(store), mode="r")
    provenance = {"tetrodes": [str(t) for t in tetrodes], "channels": channels}

    if window is None:
        segs = []
        for row in slice_table.itertuples():
            print(f"segment {row.oe_experiment_name}/{row.oe_recording_name}: samples "
                  f"{int(row.start_sample)}:{int(row.end_sample)}  t {row.t_start:.0f}..{row.t_end:.0f}s")
            seg = _segment_uv(zg, gains, col_idx, int(row.start_sample), int(row.end_sample), fs)
            segs.append(segment_emgs(seg, row.t_start, row.t_end))
        out = xr.concat(segs, dim="time")
        out.attrs.update(provenance)
        return out

    start_s, dur_s = window
    row = slice_table.iloc[0]
    s0 = int(row.start_sample) + int(start_s * fs)
    s1 = s0 + int(dur_s * fs)
    print(f"WINDOW run: {row.oe_experiment_name}, {dur_s / 60:.0f} min from {start_s / 3600:.1f} h")
    seg = _segment_uv(zg, gains, col_idx, s0, s1, fs)
    out = segment_emgs(seg, row.t_start + start_s, row.t_start + start_s + dur_s)
    out.attrs.update(provenance)
    return out
