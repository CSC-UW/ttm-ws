"""Headstage IMU read directly from the raw Open Ephys acquisition.

The Acquisition Board plugin records the headstage's BNO inertial measurement
unit as a separate 100 Hz stream (``*.IMU_port_*``) of fused outputs: Euler
angles, a quaternion, linear acceleration with gravity removed, the gravity
vector, temperature and four calibration-status channels. There is no raw
gyroscope, accelerometer or magnetometer channel. Channels are grouped by the
prefix of their name and scaled by the ``bit_volts`` in ``structure.oebin``.

Sample times come from the stream's sample counter fitted against its
``timestamps.npy`` (which jitters by several ms from sample to sample), then
placed on the session timeline the way :mod:`ttm.spikeinterface` places the
neural stream: ``t_start + (fitted timestamp - oe_t_start)`` for each
slice-table segment.
"""

from __future__ import annotations

import itertools as it
import json
import pathlib
import warnings

import numpy as np
import pandas as pd
import xarray as xr
from scipy.ndimage import uniform_filter1d

IMU_STREAM_GLOB = "*.IMU_port_*"
SENSOR_GROUPS = {
    "Eul": ("euler", "euler_angle"),
    "Quat": ("quaternion", "quaternion_component"),
    "Acc": ("linear_acceleration", "axis"),
    "Grav": ("gravity", "axis"),
    "Temp": ("temperature", None),
    "Cal": ("calibration_status", "calibration_label"),
}
INTEGER_GROUPS = ("Temp", "Cal")
MAX_RATE_DEVIATION = 1e-3
TIMESTAMP_OUTLIER_S = 0.05
TIME_CHUNK = 360_000
BIN_SAMPLES = 5
ACC_WINDOW_S = 1.0


def imu_stream_dir(
    acquisition_dir: str | pathlib.Path, row, stream: str | None = None
) -> pathlib.Path:
    """The IMU stream folder of one slice-table segment in the raw acquisition."""
    node = pathlib.Path(row.oe_settings_file).parent.name
    base = pathlib.Path(acquisition_dir) / node / row.oe_experiment_name / row.oe_recording_name / "continuous"
    hits = sorted(p for p in base.glob(stream or IMU_STREAM_GLOB) if p.is_dir())
    if not hits:
        raise FileNotFoundError(f"no IMU stream matching {stream or IMU_STREAM_GLOB!r} in {base}")
    if len(hits) > 1:
        raise ValueError(f"several IMU streams in {base}: {[p.name for p in hits]}; name one with stream=")
    return hits[0]


def oebin_stream(stream_dir: pathlib.Path) -> dict:
    """The ``structure.oebin`` entry of ``stream_dir`` (sample rate, channel names and scales)."""
    oebin = json.loads((stream_dir.parent.parent / "structure.oebin").read_text())
    for entry in oebin["continuous"]:
        if entry["folder_name"].rstrip("/") == stream_dir.name:
            return entry
    raise KeyError(f"{stream_dir.name} not listed in {stream_dir.parent.parent / 'structure.oebin'}")


def channel_groups(channels: list[dict]) -> dict[str, dict]:
    """Columns, component labels and the shared scale of each sensor group, by name prefix."""
    groups: dict[str, dict] = {}
    for j, ch in enumerate(channels):
        prefix, _, label = ch["channel_name"].partition("-")
        if prefix not in SENSOR_GROUPS:
            raise ValueError(f"unknown IMU channel {ch['channel_name']!r}; known prefixes {sorted(SENSOR_GROUPS)}")
        g = groups.setdefault(prefix, {"columns": [], "labels": [], "scales": [], "units": ch.get("units", "")})
        g["columns"].append(j)
        g["labels"].append(label)
        g["scales"].append(float(ch["bit_volts"]))
    for prefix, g in groups.items():
        if not np.allclose(g["scales"], g["scales"][0], rtol=1e-6):
            raise ValueError(f"IMU channels {prefix}-* have different scales {g['scales']}")
        g["scale"] = g.pop("scales")[0]
    return groups


def fit_counter_clock(sample_numbers: np.ndarray, timestamps: np.ndarray, fs: float) -> dict:
    """Least-squares line through the timestamps against the sample counter, outliers excluded.

    A first line through block medians (blocks of at least 100 samples) marks the
    timestamps more than ``TIMESTAMP_OUTLIER_S`` off it; the least-squares line
    through the rest is ``timestamp = intercept + slope * (n - n0)``. Returns it
    with the rate it implies, residual percentiles in ms and the outlier count.
    """
    k = (np.asarray(sample_numbers, dtype=np.int64) - int(sample_numbers[0])).astype(np.float64)
    ts = np.asarray(timestamps, dtype=np.float64)
    if k.size < 4:
        raise ValueError("an IMU segment needs at least four samples")
    edges = np.linspace(0, k.size, int(np.clip(k.size // 100, 2, 200)) + 1).astype(int)
    km = [np.median(k[a:b]) for a, b in it.pairwise(edges)]
    tm = [np.median(ts[a:b]) for a, b in it.pairwise(edges)]
    slope0 = np.polyfit(km, tm, 1)[0]
    inliers = np.abs(ts - slope0 * k - np.median(ts - slope0 * k)) <= TIMESTAMP_OUTLIER_S
    if inliers.mean() < 0.5:
        raise ValueError(f"IMU timestamps do not follow the sample counter ({inliers.mean():.0%} within "
                         f"{TIMESTAMP_OUTLIER_S} s of a line)")
    slope, intercept = np.polyfit(k[inliers], ts[inliers], 1)
    if abs(slope * fs - 1.0) > MAX_RATE_DEVIATION:
        raise ValueError(f"IMU counter runs at {1 / slope:.4f} Hz against its timestamps, not {fs:g} Hz")
    res = ts - (intercept + slope * k)
    outliers = np.abs(res) > TIMESTAMP_OUTLIER_S
    p = np.percentile(res[~outliers], [0, 0.1, 50, 99.9, 100]) * 1000
    return {
        "slope": float(slope),
        "intercept": float(intercept),
        "rate_hz": float(1.0 / slope),
        "residual_ms": dict(zip(["min", "p0.1", "median", "p99.9", "max"], np.round(p, 3).tolist())),
        "n_timestamp_outliers": int(outliers.sum()),
    }


def read_imu_segment(stream_dir: pathlib.Path, row) -> xr.Dataset:
    """One segment's IMU stream in physical units on the session timeline."""
    entry = oebin_stream(stream_dir)
    fs = float(entry["sample_rate"])
    groups = channel_groups(entry["channels"])
    n_ch = len(entry["channels"])
    raw = np.memmap(stream_dir / "continuous.dat", dtype="<i2", mode="r")
    if raw.size % n_ch:
        raise ValueError(f"{stream_dir / 'continuous.dat'} does not hold whole frames of {n_ch} channels")
    raw = raw.reshape(-1, n_ch)
    sn = np.load(stream_dir / "sample_numbers.npy")
    ts = np.load(stream_dir / "timestamps.npy")
    if not (len(sn) == len(ts) == raw.shape[0]):
        raise ValueError(f"{stream_dir}: {raw.shape[0]} frames, {len(sn)} sample numbers, {len(ts)} timestamps")
    fit = fit_counter_clock(sn, ts, fs)
    k = (sn.astype(np.int64) - int(sn[0])).astype(np.float64)
    t = float(row.t_start) + (fit["intercept"] + fit["slope"] * k - float(row.oe_t_start))

    data_vars = {}
    for prefix, g in groups.items():
        name, dim = SENSOR_GROUPS[prefix]
        counts = np.asarray(raw[:, g["columns"]])
        if prefix in INTEGER_GROUPS:
            values = counts.astype(np.int16) if g["scale"] == 1.0 else counts * np.float32(g["scale"])
        else:
            values = counts.astype(np.float32) * np.float32(g["scale"])
        attrs = {"units": g["units"].strip(), "scale": g["scale"],
                 "channels": [f"{prefix}-{lab}" if lab else prefix for lab in g["labels"]]}
        if dim is None:
            data_vars[name] = xr.Variable("time", values[:, 0], attrs)
        else:
            data_vars[name] = xr.Variable(("time", dim), values, attrs)
    quat = raw[:, groups["Quat"]["columns"]]
    stale = np.r_[False, np.all(quat[1:] == quat[:-1], axis=1)]
    data_vars["stale"] = xr.Variable("time", stale, {"long_name": "quaternion repeats the previous sample"})

    coords = {"time": ("time", t, {"units": "s", "long_name": "session time"}),
              "sample_number": ("time", sn.astype(np.int64))}
    for prefix, g in groups.items():
        name, dim = SENSOR_GROUPS[prefix]
        if dim is None:
            continue
        labels = [lab.lower() for lab in g["labels"]]
        if dim in coords and list(coords[dim][1]) != labels:
            raise ValueError(f"IMU groups sharing {dim!r} have different components: {coords[dim][1]} and {labels}")
        coords[dim] = (dim, labels)
    seg = {
        "oe_experiment_name": str(row.oe_experiment_name),
        "oe_recording_name": str(row.oe_recording_name),
        "stream": stream_dir.name,
        "fs": fs,
        "n_samples": int(raw.shape[0]),
        "n_counter_gaps": int(np.count_nonzero(np.diff(sn) != 1)),
        "stale_fraction": round(float(stale.mean()), 5),
        **{k_: v for k_, v in fit.items() if k_ not in ("slope", "intercept")},
    }
    return xr.Dataset(data_vars, coords=coords, attrs={"segments": [seg]})


def read_imu(acquisition_dir: str | pathlib.Path, slice_table: pd.DataFrame, stream: str | None = None) -> xr.Dataset:
    """Every slice-table segment's IMU stream, concatenated on the session timeline.

    ``attrs["segments"]`` holds, per segment, its Open Ephys names, the fitted
    counter rate and timestamp residuals, counter gaps, the fraction of stale
    quaternion samples, and its ``start_index``/``end_index`` along ``time``.
    """
    parts = [read_imu_segment(imu_stream_dir(acquisition_dir, row, stream), row) for row in slice_table.itertuples()]
    segments, cursor = [], 0
    for p in parts:
        seg = dict(p.attrs["segments"][0], start_index=cursor, end_index=cursor + p.sizes["time"])
        segments.append(seg)
        cursor += p.sizes["time"]
    out = xr.concat(parts, dim="time", data_vars="all", coords="different", compat="equals",
                    combine_attrs="drop_conflicts")
    out.attrs["segments"] = segments
    return out


def write_imu_store(ds: xr.Dataset, path: str | pathlib.Path) -> None:
    """Write ``ds`` losslessly: each scaled group back to int16 counts with its scale."""
    encoding = {}
    for name, var in ds.data_vars.items():
        if var.dtype.kind == "f":
            encoding[name] = {"dtype": "int16", "scale_factor": float(var.attrs["scale"]), "_FillValue": None}
    out = ds.copy()
    for name in encoding:
        out[name].attrs = {k: v for k, v in out[name].attrs.items() if k != "scale"}
    with warnings.catch_warnings():
        warnings.filterwarnings("ignore", message=".*as an integer dtype without any _FillValue")
        out.chunk({"time": TIME_CHUNK}).to_zarr(path, mode="w", encoding=encoding)


def rotation_angles(quat: np.ndarray) -> np.ndarray:
    """Angle (rad) of the rotation from each quaternion (w, x, y, z) sample to the next.

    Takes the relative rotation ``conj(q[i]) * q[i+1]`` and returns
    ``2 * atan2(|vector part|, |scalar part|)``, which needs no normalisation and
    keeps precision for small angles. Length ``n - 1``.
    """
    q = np.asarray(quat, dtype=np.float64)
    a, b = q[:-1], q[1:]
    w = np.einsum("ij,ij->i", a, b)
    v = a[:, :1] * b[:, 1:] - b[:, :1] * a[:, 1:] - np.cross(a[:, 1:], b[:, 1:])
    return 2.0 * np.arctan2(np.linalg.norm(v, axis=1), np.abs(w))


def movement(ds: xr.Dataset, *, bin_samples: int = BIN_SAMPLES, acc_window_s: float = ACC_WINDOW_S) -> xr.Dataset:
    """Head movement in bins of ``bin_samples`` IMU samples (50 ms at 100 Hz), per segment.

    ``angular_speed`` is the summed rotation angle between consecutive quaternion
    samples in the bin over the bin's duration (rad/s); a stale sample adds zero
    and the next sample's step carries its rotation. ``linear_acceleration_rms``
    is the RMS over the bin of the linear-acceleration vector after subtracting
    its centred running mean over ``acc_window_s`` (m/s^2), which removes the
    constant gravity leak of the fused output. A trailing partial bin is dropped.
    """
    times, speed, acc_rms = [], [], []
    for seg in ds.attrs["segments"]:
        s = slice(seg["start_index"], seg["end_index"])
        fs = float(seg["fs"])
        n_bins = (seg["end_index"] - seg["start_index"]) // bin_samples
        n = n_bins * bin_samples
        theta = np.r_[0.0, rotation_angles(ds["quaternion"].isel(time=s).values)][:n]
        acc = ds["linear_acceleration"].isel(time=s).values.astype(np.float64)
        width = max(1, int(round(acc_window_s * fs)) | 1)
        resid = acc - uniform_filter1d(acc, size=width, axis=0, mode="nearest")
        mag2 = np.einsum("ij,ij->i", resid, resid)[:n]
        t = ds["time"].isel(time=s).values[:n]
        times.append(t.reshape(n_bins, bin_samples).mean(axis=1))
        speed.append(theta.reshape(n_bins, bin_samples).sum(axis=1) * fs / bin_samples)
        acc_rms.append(np.sqrt(mag2.reshape(n_bins, bin_samples).mean(axis=1)))
    return xr.Dataset(
        {
            "angular_speed": ("time", np.concatenate(speed).astype(np.float32),
                              {"units": "rad/s", "long_name": "head angular speed from the quaternion"}),
            "linear_acceleration_rms": ("time", np.concatenate(acc_rms).astype(np.float32),
                                        {"units": "m/s^2",
                                         "long_name": f"RMS linear acceleration about its {acc_window_s:g} s running mean"}),
        },
        coords={"time": ("time", np.concatenate(times), {"units": "s", "long_name": "session time"})},
        attrs={"bin_samples": bin_samples, "acc_window_s": acc_window_s,
               "fs": float(ds.attrs["segments"][0]["fs"]) / bin_samples},
    )
