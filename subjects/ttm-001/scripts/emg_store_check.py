"""Compare TTM-001-48H's synthetic EMG store with ttm-emg's current code on one window.

The store (synthetic_emg_methods.zarr, written 2026-06-01) carries no attributes. This recomputes
ttm-emg's 30 min validation window (10 h into the first segment) from the manifest's emgTetrodes and
compares both estimators with the stored values over the same span.

    PYTHONPATH=packages/ttm/src .venv/bin/python subjects/ttm-001/scripts/emg_store_check.py
"""

import argparse

import numpy as np
import pandas as pd
import xarray as xr

from ttm import emg as emg_lib
from ttm.cli._common import add_experiment_args, experiment_from_args

p = argparse.ArgumentParser()
add_experiment_args(p)
exp = experiment_from_args(p.parse_args(["--subject", "TTM-001", "--experiment", "TTM-001-48H"]))
new = emg_lib.synthetic_emg_from_store(
    exp.store_path("blosc-zstd"), pd.read_csv(exp.slice_table_path), tetrodes=tuple(exp.emgTetrodes),
    bad_channels=tuple(exp.badChannels), window=(10 * 3600, 1800),
).compute()
old = xr.open_zarr(exp.emg_path)
t0, t1 = float(new.time[0]), float(new.time[-1])
o = old.sel(time=slice(t0 - 1e-6, t1 + 1e-6)).compute()
n = min(new.sizes["time"], o.sizes["time"])

print(f"store: {exp.emg_path}, attributes {dict(old.attrs)}")
print(f"current code: tetrodes {new.attrs['tetrodes']}, channels {new.attrs['channels']}")
print(f"window {t0:.2f} to {t1:.2f} s: {new.sizes['time']} samples now, {o.sizes['time']} stored")
print(f"largest difference between the time coordinates: {np.abs(new.time.values[:n] - o.time.values[:n]).max():.4f} s")
for v in ["per_window", "global"]:
    a, b = new[v].values[:n], o[v].values[:n]
    ok = np.isfinite(a) & np.isfinite(b)
    print(f"{v}: r = {np.corrcoef(a[ok], b[ok])[0, 1]:.5f}, largest |difference| {np.abs(a[ok] - b[ok]).max():.3g}, "
          f"median now {np.median(a[ok]):.4g}, stored {np.median(b[ok]):.4g}")
print("global z-scores each channel over the span it is given: this window here, each recorded segment in the store.")
