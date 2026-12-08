"""The loupe visualization hand-off: build a bundle on the server, view it on a laptop.

``ttm-viz-bundle`` (server) assembles ``<session>/viz_bundle/``: the EMG store
and the IMU movement store (``ttm-imu``, when it exists) copied verbatim, the 125 Hz tetrode-lead LFP re-exported as a plain xarray
zarr, the sorting flattened to ``spikes.parquet`` in session seconds, the loupe
``state_definitions.json`` and a ``manifest.json``. Units the sort's
``periodic_locks.csv`` flags as locked to a periodic signal (``ttm-sort
periodic``) are left out, unless ``--keep-periodic``. ``ttm-fetch-bundle viz``
copies it; ``ttm-loupe --data-dir DIR`` views it with no SpikeInterface, no
source recording and no server mounts (install extra ``viz``).
"""

from __future__ import annotations

import argparse
import datetime as dt
import json
import pathlib
import re
import shutil
from importlib import resources

import numpy as np
import polars as pl

from ttm.cli._common import (
    add_experiment_args,
    experiment_from_args,
    line_buffered,
)
from ttm.viz import _tetrode_sort_key, tetrode_color_map

EMG_FILENAME = "synthetic_emg_methods.zarr"
LFP_FILENAME = "lfp.125hz.zarr"
SPIKES_FILENAME = "spikes.parquet"
STATE_DEFINITIONS_FILENAME = "state_definitions.json"
DEFAULT_SORTINGS_SUBDIR = "sortings_seed42_pcafix"
DEFAULT_SORTING = "blosc-43200s-train3600s"
DEFAULT_SOURCE_COMPRESSOR = "blosc-zstd"
EMG_METHODS = ("per_window", "global")
EMG_COLORS = {"per_window": "#1f77b4", "global": "#ff7f0e"}
IMU_MOVEMENT_FILENAME = "imu_movement.zarr"
IMU_MEASURES = ("angular_speed", "linear_acceleration_rms")
IMU_COLORS = {"angular_speed": "#d62728", "linear_acceleration_rms": "#2ca02c"}
SEPARATOR_PARAMS = {"gap": 0.6, "color": "#888888", "width": 1.0}


def build_spike_dataframe(aggregated, source_recording) -> pl.DataFrame:
    """Flatten an aggregated sorting to (time, unit_id, tetrode) in one pass.

    One ``sample_index_to_time`` call over the whole spike vector decompresses
    the recording's lazy time vector once, not once per unit.
    """
    sv = aggregated.to_spike_vector()
    frames = np.asarray(sv["sample_index"])
    unit_idx = np.asarray(sv["unit_index"])
    times = np.asarray(source_recording.sample_index_to_time(frames, segment_index=0))
    unit_ids = np.asarray(aggregated.unit_ids)
    groups = np.asarray(aggregated.get_property("group"))
    return pl.DataFrame({
        "time": times.astype(np.float64),
        "unit_id": unit_ids[unit_idx].astype(np.int32),
        "tt_num": (groups[unit_idx] + 1).astype(np.int16),
    }).with_columns(("TT" + pl.col("tt_num").cast(pl.String)).alias("tetrode")).drop("tt_num")


def tetrode_separators(spikes: pl.DataFrame) -> tuple[list[str], list[int] | None]:
    """Ordered tetrode labels + the last unit_id of each tetrode but the final one.

    Returns ``None`` boundaries when unit_ids are not tetrode-contiguous.
    """
    per_unit = spikes.select("unit_id", "tetrode").unique().sort("unit_id")
    tetrodes = sorted(per_unit["tetrode"].unique().to_list(), key=_tetrode_sort_key)
    spans = {tt: (int(per_unit.filter(pl.col("tetrode") == tt)["unit_id"].min()),
                  int(per_unit.filter(pl.col("tetrode") == tt)["unit_id"].max())) for tt in tetrodes}
    ordered = [spans[tt] for tt in tetrodes]
    contiguous = all(ordered[i][1] < ordered[i + 1][0] for i in range(len(ordered) - 1))
    if not contiguous:
        return tetrodes, None
    return tetrodes, [spans[tt][1] for tt in tetrodes[:-1]]


def _copytree(src: pathlib.Path, dst: pathlib.Path, *, overwrite: bool) -> None:
    if dst.exists():
        if not overwrite:
            print(f"  exists, skipping: {dst}")
            return
        shutil.rmtree(dst)
    print(f"  copy {src} -> {dst}")
    shutil.copytree(src, dst)


def main_build(argv: list[str] | None = None) -> None:
    line_buffered()
    import spikeinterface as si

    from ttm.lfp import make_subsampled_lfp, open_lfps_dataarray
    from ttm.periodic import read_periodic_units

    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    add_experiment_args(p)
    p.add_argument("--sorting", default=DEFAULT_SORTING)
    p.add_argument("--sortings-subdir", default=DEFAULT_SORTINGS_SUBDIR)
    p.add_argument("--sorting-folder", default="aggregated",
                   help="Saved sorting inside the sorting's directory (default aggregated)")
    p.add_argument("--source-compressor", default=DEFAULT_SOURCE_COMPRESSOR)
    p.add_argument("--bundle", type=pathlib.Path, default=None, help="Output dir (default <session>/viz_bundle)")
    p.add_argument("--overwrite", action="store_true")
    p.add_argument("--no-imu", action="store_true", help="leave the IMU movement store out of the bundle")
    p.add_argument("--keep-periodic", action="store_true",
                   help="keep the units periodic_locks.csv flags as locked to a periodic signal")
    a = p.parse_args(argv)
    exp = experiment_from_args(a)

    sub_lfp = exp.subsampled_lfp_path(125)
    aggregated_dir = exp.sorting_dir(a.sorting, a.sortings_subdir) / a.sorting_folder
    bundle = a.bundle or exp.viz_bundle_dir
    bundle.mkdir(parents=True, exist_ok=True)
    print(f"Bundle -> {bundle}")

    print("[1/6] EMG")
    _copytree(exp.emg_path, bundle / EMG_FILENAME, overwrite=a.overwrite)

    print("[2/6] IMU movement")
    with_imu = False
    if a.no_imu:
        print("  skipped (--no-imu)")
    elif not exp.imu_movement_path.exists():
        print(f"  no IMU movement store at {exp.imu_movement_path} (ttm-imu makes it); bundling without it")
    else:
        _copytree(exp.imu_movement_path, bundle / IMU_MOVEMENT_FILENAME, overwrite=a.overwrite)
        with_imu = True

    print("[3/6] 125 Hz LFP")
    if not sub_lfp.exists():
        print(f"  building 125 Hz sub-LFP (missing): {sub_lfp}")
        make_subsampled_lfp(exp.lfp_path, sub_lfp, resample_rate=125, n_jobs=16)
    bundle_lfp = bundle / LFP_FILENAME
    da = open_lfps_dataarray(sub_lfp)
    if bundle_lfp.exists() and not a.overwrite:
        print(f"  exists, skipping: {bundle_lfp}")
    else:
        if bundle_lfp.exists():
            shutil.rmtree(bundle_lfp)
        print(f"  re-export {da.shape} @ {float(da.attrs['fs']):.1f} Hz -> {bundle_lfp}")
        da.to_dataset(name="lfp").to_zarr(bundle_lfp, mode="w")
    tetrodes_lfp = [str(t) for t in np.asarray(da["tetrode"].values)]

    print("[4/6] spikes")
    spikes_path = bundle / SPIKES_FILENAME
    left_out = None
    if spikes_path.exists() and not a.overwrite:
        print(f"  exists, skipping: {spikes_path}")
        spikes = pl.read_parquet(spikes_path)
    else:
        agg = si.load(str(aggregated_dir))
        periodic = None if a.keep_periodic else read_periodic_units(aggregated_dir.parent)
        if periodic is not None:
            left_out = [int(u) for u in agg.unit_ids if str(u) in {str(x) for x in periodic}]
            agg = agg.remove_units(left_out) if left_out else agg
            print(f"  left out as periodic (periodic_locks.csv): {left_out or 'none'}")
        spikes = build_spike_dataframe(agg, si.read_zarr(str(exp.store_path(a.source_compressor))))
        spikes.write_parquet(spikes_path, compression="zstd")
    tetrode_order, boundaries = tetrode_separators(spikes)
    if boundaries is None:
        print("  unit_ids are not tetrode-contiguous: no separators; ttm-loupe splits the raster by tetrode")
    n_units = int(spikes["unit_id"].n_unique())
    print(f"  {spikes.height} spikes, {n_units} units, {len(tetrode_order)} tetrodes -> {spikes_path}")

    print("[5/6] state definitions")
    (bundle / STATE_DEFINITIONS_FILENAME).write_text(
        (resources.files("ttm.assets") / STATE_DEFINITIONS_FILENAME).read_text()
    )

    print("[6/6] manifest")
    manifest = {
        "subject": exp.subject, "experiment": exp.experiment, "session": exp.session,
        "sorting": a.sorting, "sortings_subdir": a.sortings_subdir, "sorting_folder": a.sorting_folder,
        "source_compressor": a.source_compressor,
        "created": dt.datetime.now().astimezone().isoformat(timespec="seconds"),
        "lfp": {"fs": float(da.attrs["fs"]), "n_samples": int(da.sizes["time"]),
                "n_channels": int(da.sizes["channel"]), "tetrodes": tetrodes_lfp},
        "spikes": {"n_spikes": int(spikes.height), "n_units": n_units,
                   "tetrode_order": tetrode_order, "separator_boundaries": boundaries,
                   "left_out_periodic": left_out},
        "emg_methods": list(EMG_METHODS),
        "imu_measures": list(IMU_MEASURES) if with_imu else [],
        "state_definitions": STATE_DEFINITIONS_FILENAME,
    }
    (bundle / "manifest.json").write_text(json.dumps(manifest, indent=2) + "\n")
    print(json.dumps(manifest, indent=2))
    print(f"\nDONE. Fetch on your laptop with:\n  ttm-fetch-bundle viz --subject {exp.subject} "
          f"--experiment {exp.experiment} --dest <drive>/{exp.session}_viz")


def main_loupe(argv: list[str] | None = None) -> None:
    import loupe as lp
    import xarray as xr

    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--data-dir", type=pathlib.Path, required=True, help="Bundle folder from ttm-fetch-bundle viz")
    p.add_argument("--window-len", type=float, default=10.0, help="Initial window length (s)")
    p.add_argument("--no-imu", action="store_true", help="hide the IMU movement traces")
    a = p.parse_args(argv)
    d = a.data_dir
    for name in (SPIKES_FILENAME, LFP_FILENAME, EMG_FILENAME, STATE_DEFINITIONS_FILENAME):
        if not (d / name).exists():
            raise FileNotFoundError(f"{name} not found in {d}; build with ttm-viz-bundle and fetch with ttm-fetch-bundle viz")

    emg = xr.open_zarr(d / EMG_FILENAME)[list(EMG_METHODS)].to_dataarray(dim="method").load()
    imu = None
    if not a.no_imu and (d / IMU_MOVEMENT_FILENAME).exists():
        imu = xr.open_zarr(d / IMU_MOVEMENT_FILENAME)[list(IMU_MEASURES)].to_dataarray(dim="measure").load()
    da = xr.open_zarr(d / LFP_FILENAME)["lfp"].load()
    tetrodes = [str(t) for t in np.asarray(da["tetrode"].values)]
    da = da.assign_coords(tt_num=("channel", np.array([int(re.findall(r"\d+", t)[0]) for t in tetrodes])))
    spikes = pl.read_parquet(d / SPIKES_FILENAME)
    tt_order, separators = tetrode_separators(spikes)
    palette = tetrode_color_map(tt_order) | tetrode_color_map(tetrodes)
    print(f"EMG {dict(emg.sizes)} | IMU {dict(imu.sizes) if imu is not None else 'none'} | sub-LFP {da.shape} @ {float(da.attrs['fs']):.1f} Hz ({len(tetrodes)} leads) | "
          f"{spikes.height} spikes from {spikes['unit_id'].n_unique()} units across {len(tt_order)} tetrodes")
    if separators is None:
        print("  NOTE: unit_ids not tetrode-contiguous; falling back to split_by='tetrode'.")
        raster = lp.RasterConfig(spikes, time_col="time", order_by="unit_id", split_by="tetrode",
                                 palette=palette, array_name="units")
    else:
        raster = lp.RasterConfig(spikes, time_col="time", order_by="unit_id", split_by=None, hue="tetrode",
                                 palette=palette, horizontal_separators=separators,
                                 separator_params=SEPARATOR_PARAMS, array_name="units")
    traces = [lp.TraceConfig(emg, mode="stacked-subplots", hue="method", palette=EMG_COLORS,
                             array_name="EMG", add_bottom_spine=True)]
    if imu is not None:
        traces.append(lp.TraceConfig(imu, mode="stacked-subplots", hue="measure", palette=IMU_COLORS,
                                     array_name="IMU", add_bottom_spine=True))
    traces += [lp.TraceConfig(da, mode="dense", order_by="tt_num", descending=True, hue="tetrode",
                              palette=palette, array_name="LFP"),
               raster]
    lp.view(
        traces,
        window_len=a.window_len,
        state_definitions=str(d / STATE_DEFINITIONS_FILENAME),
    )


if __name__ == "__main__":
    main_build()
