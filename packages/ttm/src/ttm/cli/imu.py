"""``ttm-imu``: the headstage IMU on the session timeline, and head movement against EMG.

Reads the IMU stream of every slice-table segment from the raw acquisition on
the ``archive`` remote and writes ``<session>.imu.zarr`` (every channel at
100 Hz in physical units, stored as the recorded int16 counts) to the session
directory and ``imu_movement.zarr`` (angular speed and linear-acceleration
RMS in 50 ms bins, ``ttm.imu.movement``) to the experiment directory. Then
plots movement against the synthetic EMG and SWA for the whole session and in
the 10 min windows ``ttm-emg --full`` zooms to, using whichever of those
stores exist. ``--plot-only`` re-plots from the saved movement store.
"""

from __future__ import annotations

import argparse

import numpy as np
import pandas as pd
import xarray as xr
from scipy.ndimage import uniform_filter1d

from ttm import experiment as ep
from ttm import imu as imu_lib
from ttm import power
from ttm.cli._common import (
    add_experiment_args,
    experiment_from_args,
    line_buffered,
)
from ttm.cli.emg import _overlay, zoom_windows

FULL_SMOOTH_S = 60.0
ZOOM_SWA_SMOOTH_S = 10.0
ZOOM_HALF_WIDTH_H = 5.0 / 60.0


def _moving_mean(x: np.ndarray, n: int) -> np.ndarray:
    if n <= 1:
        return x
    ok = np.isfinite(x)
    num = uniform_filter1d(np.where(ok, x, 0.0).astype(np.float64), n, mode="nearest")
    den = uniform_filter1d(ok.astype(np.float64), n, mode="nearest")
    with np.errstate(invalid="ignore", divide="ignore"):
        return num / den


def _panel(ax, da, *, color, label, smooth_s, xlim_h, log, top_pct=None):
    t = da["time"].values
    if xlim_h is not None:
        keep = (t >= xlim_h[0] * 3600) & (t <= xlim_h[1] * 3600)
        da, t = da[keep], t[keep]
    fs = 1.0 / float(np.median(np.diff(t[: min(t.size, 1000)])))
    y = _moving_mean(np.asarray(da.values, dtype=np.float64), int(round(smooth_s * fs)))
    step = max(1, int(fs * smooth_s / 10))
    ax.plot(t[::step] / 3600.0, y[::step], lw=0.6, color=color)
    ax.set_ylabel(label)
    if log:
        ax.set_yscale("log")
    elif top_pct is not None and np.isfinite(y).any():
        ax.set_ylim(min(0.0, float(np.nanmin(y))), float(np.nanpercentile(y, top_pct)) * 1.08)
    ax.margins(x=0)


def plot_movement(mv, emg, swa, params, out_png, *, xlim_h=None, title=""):
    """Movement panels between EMG (top, if given) and SWA (bottom, if given)."""
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    full = xlim_h is None
    panels = []
    if emg is not None:
        panels.append((emg, dict(color="C0", label="EMG\nper_window", smooth_s=FULL_SMOOTH_S if full else 0, log=False)))
    panels.append((mv["angular_speed"], dict(color="C3", label="angular speed\n(rad/s)",
                                             smooth_s=FULL_SMOOTH_S if full else 0, log=True)))
    panels.append((mv["linear_acceleration_rms"], dict(color="C2", label="linear acc RMS\n(m/s$^2$)",
                                                       smooth_s=FULL_SMOOTH_S if full else 0, log=True)))
    if swa is not None:
        panels.append((swa, dict(color="C1", label="SWA\n(delta uV$^2$)",
                                 smooth_s=FULL_SMOOTH_S if full else ZOOM_SWA_SMOOTH_S, log=False,
                                 top_pct=99.5 if full else 98.0)))
    fig, axs = plt.subplots(len(panels), 1, figsize=(14, 1.9 * len(panels) + 0.8), sharex=True, squeeze=False)
    axs = axs[:, 0]
    for ax, (da, kw) in zip(axs, panels):
        _panel(ax, da, xlim_h=xlim_h, **kw)
    if xlim_h is not None:
        axs[0].set_xlim(*xlim_h)
    for ax in axs:
        _overlay(ax, params)
    smooth = f"{FULL_SMOOTH_S:g} s moving mean" if full else f"50 ms bins, SWA {ZOOM_SWA_SMOOTH_S:g} s moving mean"
    axs[-1].set_xlabel(f"session time (h), {smooth}   [gold=lights-on, dark=lights-off, red=deprivation]")
    axs[0].set_title(title)
    fig.tight_layout()
    out_png.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_png, dpi=120, bbox_inches="tight")
    plt.close(fig)
    print(f"saved {out_png}")


def main(argv: list[str] | None = None) -> None:
    line_buffered()
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    add_experiment_args(p)
    p.add_argument("--plot-only", action="store_true", help="skip extraction; re-plot from the saved movement store")
    p.add_argument("--overwrite", action="store_true", help="replace existing IMU stores")
    p.add_argument("--stream", default=None,
                   help=f"IMU stream folder name or glob (default {imu_lib.IMU_STREAM_GLOB!r}, which must match one)")
    a = p.parse_args(argv)
    exp = experiment_from_args(a)
    params = ep.load_experiment_params(exp.experiment_params_path)

    if a.plot_only:
        mv = xr.open_zarr(exp.imu_movement_path).load()
        print(f"loaded {exp.imu_movement_path} ({mv.sizes['time']} bins)")
    else:
        existing = [str(q) for q in (exp.imu_path, exp.imu_movement_path) if q.exists()]
        if existing and not a.overwrite:
            p.error(f"{', '.join(existing)} exist; pass --overwrite to replace, or --plot-only")
        ds = imu_lib.read_imu(exp.acquisition_dir, pd.read_csv(exp.slice_table_path), stream=a.stream)
        for seg in ds.attrs["segments"]:
            print(f"segment {seg['oe_experiment_name']}/{seg['oe_recording_name']} {seg['stream']}: "
                  f"{seg['n_samples']} samples, counter {seg['rate_hz']:.6f} Hz against its timestamps, "
                  f"residual {seg['residual_ms']['min']:.2f} to {seg['residual_ms']['max']:.2f} ms, "
                  f"{seg['n_timestamp_outliers']} outlier timestamps, {seg['n_counter_gaps']} counter gaps, "
                  f"{seg['stale_fraction']:.2%} stale quaternions")
        imu_lib.write_imu_store(ds, exp.imu_path)
        print(f"saved {exp.imu_path}")
        mv = imu_lib.movement(ds)
        exp.imu_movement_path.parent.mkdir(parents=True, exist_ok=True)
        mv.to_zarr(exp.imu_movement_path, mode="w")
        print(f"saved {exp.imu_movement_path} ({mv.sizes['time']} bins at {mv.attrs['fs']:g} Hz)")

    emg_ds = xr.open_zarr(exp.emg_path).load() if exp.emg_path.exists() else None
    emg = emg_ds["per_window"] if emg_ds is not None else None
    if emg is None:
        print(f"no EMG store at {exp.emg_path}: plotting without EMG and without zooms")
    swa = None
    if exp.idelta_path.exists():
        swa = power.replace_outliers_per_tetrode(power.open_instantaneous_power(exp.idelta_path).compute()).mean("tetrode")
    else:
        print(f"no SWA store at {exp.idelta_path}: plotting without SWA")

    name = f"{exp.subject} {exp.experiment}"
    plot_movement(mv, emg, swa, params, exp.figures_dir / "imu_movement_vs_emg_full.png",
                  title=f"{name}: head movement (IMU) against EMG and SWA, full session")
    if emg_ds is not None:
        for label, center_s in zoom_windows(emg_ds, params):
            c_h = center_s / 3600.0
            plot_movement(mv, emg, swa, params, exp.figures_dir / f"imu_movement_vs_emg_zoom_{label}.png",
                          xlim_h=(c_h - ZOOM_HALF_WIDTH_H, c_h + ZOOM_HALF_WIDTH_H),
                          title=f"{name}: 10 min at {label} (session {c_h:.2f} h)")
    print("DONE")


if __name__ == "__main__":
    main()
