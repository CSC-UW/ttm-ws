import json

import numpy as np
import pandas as pd
import pytest
import xarray as xr

from ttm import imu

FOLDER = "Acquisition_Board-101.IMU_port_A"
NODE = "Record Node 102"
CHANNELS = (
    [(f"Eul-{c}", 0.0625, "Deg.") for c in "YRP"]
    + [(f"Quat-{c}", 6.10352e-05, "") for c in "WXYZ"]
    + [(f"Acc-{c}", 0.0099999998, "m/s^2") for c in "XYZ"]
    + [(f"Grav-{c}", 0.0099999998, "m/s^2") for c in "XYZ"]
    + [("Temp", 1.0, "°C")]
    + [(f"Cal-{c}", 1.0, "") for c in ("Mag", "Acc", "Gyr", "Sys")]
)
COL = {name: j for j, (name, _, _) in enumerate(CHANNELS)}


def _frames(n, rate_rad_s=0.0, fs=100.0):
    f = np.zeros((n, len(CHANNELS)), dtype=np.int16)
    theta = rate_rad_s * np.arange(n) / fs
    f[:, COL["Quat-W"]] = np.round(np.cos(theta / 2) * 2**14)
    f[:, COL["Quat-X"]] = np.round(np.sin(theta / 2) * 2**14)
    f[:, COL["Temp"]] = 35
    f[:, COL["Cal-Mag"]] = 3
    f[:, COL["Grav-Z"]] = 981
    return f


def _write_stream(acq, exp, rec, frames, sample_numbers, timestamps, folder=FOLDER, channels=CHANNELS):
    rec_dir = acq / NODE / exp / rec
    sd = rec_dir / "continuous" / folder
    sd.mkdir(parents=True)
    frames.astype("<i2").tofile(sd / "continuous.dat")
    np.save(sd / "sample_numbers.npy", np.asarray(sample_numbers, dtype=np.int64))
    np.save(sd / "timestamps.npy", np.asarray(timestamps, dtype=np.float64))
    oebin = {"continuous": [{"folder_name": folder + "/", "sample_rate": 100.0, "num_channels": len(channels),
                             "channels": [{"channel_name": n, "bit_volts": b, "units": u} for n, b, u in channels]}]}
    (rec_dir / "structure.oebin").write_text(json.dumps(oebin))


def _row(acq, exp="experiment1", rec="recording1", oe_t_start=49.998, t_start=10.0):
    return {"oe_experiment_name": exp, "oe_recording_name": rec,
            "oe_settings_file": str(acq / NODE / "settings.xml"), "oe_t_start": oe_t_start, "t_start": t_start}


def _session(tmp_path, n=1000, rate_rad_s=0.0, jitter=True):
    acq = tmp_path / "acq"
    sn = 5000 + np.arange(n)
    rng = np.random.default_rng(0)
    ts = 50.0 + (sn - 5000) / 100.0 + (rng.uniform(0, 0.005, n) if jitter else 0.0)
    ts[n // 2] += 100.0
    frames = _frames(n, rate_rad_s)
    _write_stream(acq, "experiment1", "recording1", frames, sn, ts)
    return acq, frames, pd.DataFrame([_row(acq)])


def test_read_imu_places_samples_on_the_session_timeline(tmp_path) -> None:
    acq, _, table = _session(tmp_path)
    ds = imu.read_imu(acq, table)
    k = np.arange(ds.sizes["time"])
    expected = 10.0 + (50.0 - 49.998) + k / 100.0
    assert np.abs(ds["time"].values - expected).max() < 0.006
    seg = ds.attrs["segments"][0]
    assert seg["n_timestamp_outliers"] == 1
    assert seg["rate_hz"] == pytest.approx(100.0, rel=1e-4)
    assert (seg["start_index"], seg["end_index"]) == (0, 1000)
    assert ds["sample_number"].values[0] == 5000


def test_read_imu_scales_each_group_and_flags_stale_quaternions(tmp_path) -> None:
    acq = tmp_path / "acq"
    n = 20
    f = _frames(n, rate_rad_s=1.0)
    f[:, COL["Acc-X"]] = 123
    f[10, :] = f[9, :]
    f[10, COL["Acc-X"]] = 7
    _write_stream(acq, "experiment1", "recording1", f, np.arange(n), np.arange(n) / 100.0)
    ds = imu.read_imu(acq, pd.DataFrame([_row(acq, oe_t_start=0.0, t_start=0.0)]))
    assert ds["quaternion"].sel(quaternion_component="w").values[0] == pytest.approx(1.0, abs=1e-6)
    assert ds["linear_acceleration"].sel(axis="x").values[0] == pytest.approx(1.23, abs=1e-6)
    assert ds["gravity"].sel(axis="z").values[0] == pytest.approx(9.81, abs=1e-5)
    assert ds["temperature"].dtype == np.int16 and int(ds["temperature"][0]) == 35
    assert ds["calibration_status"].sel(calibration_label="mag").values.tolist() == [3] * n
    assert list(ds["euler_angle"].values) == ["y", "r", "p"]
    assert np.flatnonzero(ds["stale"].values).tolist() == [10]


def test_imu_store_round_trip_is_lossless(tmp_path) -> None:
    acq, frames, table = _session(tmp_path, rate_rad_s=3.0)
    ds = imu.read_imu(acq, table)
    imu.write_imu_store(ds, tmp_path / "imu.zarr")
    back = xr.open_zarr(tmp_path / "imu.zarr").load()
    for name, var in (("quaternion", "Quat-"), ("linear_acceleration", "Acc-"), ("euler", "Eul-")):
        cols = [COL[c] for c, _, _ in CHANNELS if c.startswith(var)]
        scale = CHANNELS[cols[0]][1]
        assert np.array_equal(np.round(back[name].values / scale).astype(int), frames[:, cols])
    assert np.array_equal(back["calibration_status"].values, frames[:, [COL["Cal-Mag"], COL["Cal-Acc"],
                                                                         COL["Cal-Gyr"], COL["Cal-Sys"]]])
    assert np.array_equal(back["time"].values, ds["time"].values)
    assert back.attrs["segments"] == ds.attrs["segments"]


def test_read_imu_concatenates_segments(tmp_path) -> None:
    acq = tmp_path / "acq"
    rows = []
    for exp, t_start in (("experiment1", 0.0), ("experiment2", 1000.0)):
        _write_stream(acq, exp, "recording1", _frames(300), np.arange(300), 7.0 + np.arange(300) / 100.0)
        rows.append(_row(acq, exp=exp, oe_t_start=7.0, t_start=t_start))
    ds = imu.read_imu(acq, pd.DataFrame(rows))
    assert ds.sizes["time"] == 600
    assert ds["time"].values[300] == pytest.approx(1000.0)
    assert [(s["start_index"], s["end_index"]) for s in ds.attrs["segments"]] == [(0, 300), (300, 600)]


def test_rotation_angles() -> None:
    theta = 0.01 * np.arange(50)
    q = np.c_[np.cos(theta / 2), np.zeros(50), np.zeros(50), np.sin(theta / 2)]
    assert np.allclose(imu.rotation_angles(q), 0.01)
    assert np.allclose(imu.rotation_angles(np.r_[q[:1], -q[:1]]), 0.0)
    assert np.allclose(imu.rotation_angles(3 * q), 0.01)


def test_movement_bins_angular_speed_and_detrended_acceleration(tmp_path) -> None:
    acq = tmp_path / "acq"
    n = 2000
    f = _frames(n, rate_rad_s=2.0)
    stale = np.arange(4, n, 5)
    f[stale, COL["Quat-W"]:COL["Quat-Z"] + 1] = f[stale - 1, COL["Quat-W"]:COL["Quat-Z"] + 1]
    f[:, COL["Acc-X"]] = 10
    f[:, COL["Acc-Y"]] = np.round(100 * np.sin(2 * np.pi * 20 * np.arange(n) / 100.0))
    _write_stream(acq, "experiment1", "recording1", f, np.arange(n), np.arange(n) / 100.0)
    ds = imu.read_imu(acq, pd.DataFrame([_row(acq, oe_t_start=0.0, t_start=0.0)]))
    mv = imu.movement(ds)
    assert mv.sizes["time"] == n // 5
    assert mv.attrs["fs"] == 20.0
    assert np.allclose(mv["angular_speed"].values[1:], 2.0, atol=0.05)
    assert np.allclose(mv["linear_acceleration_rms"].values[20:-20], 1 / np.sqrt(2), atol=0.03)
    assert mv["time"].values[0] == pytest.approx(0.02)


def test_movement_of_a_still_head_is_zero(tmp_path) -> None:
    acq = tmp_path / "acq"
    f = _frames(500)
    f[:, COL["Acc-X"]] = 10
    _write_stream(acq, "experiment1", "recording1", f, np.arange(500), np.arange(500) / 100.0)
    mv = imu.movement(imu.read_imu(acq, pd.DataFrame([_row(acq, oe_t_start=0.0, t_start=0.0)])))
    assert np.all(mv["angular_speed"].values == 0)
    assert np.allclose(mv["linear_acceleration_rms"].values, 0.0, atol=1e-6)


def test_read_imu_refuses_unexpected_streams(tmp_path) -> None:
    acq = tmp_path / "acq"
    bad = [("Mag-X", 1.0, "uT")] + CHANNELS[1:]
    _write_stream(acq, "experiment1", "recording1", _frames(10), np.arange(10), np.arange(10) / 100.0, channels=bad)
    table = pd.DataFrame([_row(acq, oe_t_start=0.0, t_start=0.0)])
    with pytest.raises(ValueError, match="unknown IMU channel"):
        imu.read_imu(acq, table)
    _write_stream(acq, "experiment1", "recording2", _frames(10), np.arange(10), np.arange(10) / 50.0)
    with pytest.raises(ValueError, match="do not follow|not 100 Hz"):
        imu.read_imu(acq, pd.DataFrame([_row(acq, rec="recording2", oe_t_start=0.0, t_start=0.0)]))
    with pytest.raises(FileNotFoundError):
        imu.read_imu(acq, pd.DataFrame([_row(acq, rec="recording3")]))
    (acq / NODE / "experiment1" / "recording1" / "continuous" / "Acquisition_Board-101.IMU_port_B").mkdir()
    with pytest.raises(ValueError, match="several IMU streams"):
        imu.read_imu(acq, table)
