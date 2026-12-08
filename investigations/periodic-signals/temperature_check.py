"""The bursts' rate against the headstage IMU's temperature: the intervals between consecutive spikes
of a unit that is the bursts (TTM-003-48H `main` unit 9, locked to them at 0.93) within 2 ms of a 20.04
to 20.09 Hz period, their mean rate in 10 min bins next to the mean of the IMU store's `temperature`
(1 degree steps) over the same bins, the correlation of the two and of their changes over 1 h, and the
slope of rate on temperature.
~/projects/ttm-ws/.venv/bin/python temperature_check.py SESSION_DIR RUN UNIT"""
import argparse
import pathlib

import numpy as np
import spikeinterface as si
import xarray as xr
from scipy.stats import spearmanr

FS = 30000.0
BIN_S = 600


def main(a):
    d = pathlib.Path(a.session_dir)
    t = si.load(d / "sortings_carry" / a.run / "sorting").get_unit_spike_train(a.unit)
    ds = xr.open_zarr(d / f"{d.name}.imu.zarr")
    it, temp = ds["time"].values, ds["temperature"].values.astype(float)
    dt = np.diff(t)
    ok = (dt > round(FS / 20.09) - 60) & (dt < round(FS / 20.04) + 60)
    tm, dd = t[1:][ok], dt[ok]
    B = int(BIN_S * FS)
    nb = int(t[-1] // B)
    rate, T = np.full(nb, np.nan), np.full(nb, np.nan)
    bi = (tm // B).astype(int)
    for b in range(nb):
        m = bi == b
        if m.sum() > 500:
            rate[b] = FS / dd[m].mean()
        im = (it >= b * BIN_S) & (it < (b + 1) * BIN_S)
        if im.any():
            T[b] = temp[im].mean()
    g = np.isfinite(rate) & np.isfinite(T)
    sl = np.polyfit(T[g], rate[g], 1)[0]
    k = 3600 // BIN_S
    dr, dT = rate[k:] - rate[:-k], T[k:] - T[:-k]
    gg = np.isfinite(dr) & np.isfinite(dT)
    print(f"{d.name} {a.run} unit {a.unit}: {len(t)} spikes, {ok.sum()} intervals a period apart; {g.sum()} of {nb} "
          f"{BIN_S // 60} min bins; rate {np.nanmin(rate):.4f} to {np.nanmax(rate):.4f} Hz, temperature "
          f"{np.nanmin(T):.2f} to {np.nanmax(T):.2f}")
    print(f"Pearson {np.corrcoef(rate[g], T[g])[0, 1]:.3f}, Spearman {spearmanr(rate[g], T[g]).statistic:.3f}; "
          f"changes over 1 h: Pearson {np.corrcoef(dr[gg], dT[gg])[0, 1]:.3f}; slope {sl * 1000:.2f} mHz per degree "
          f"({sl / np.nanmean(rate) * 1e6:.0f} ppm per degree)")
    for b in range(0, nb, 2 * k):
        print(f"  {b * BIN_S / 3600:4.0f} h: {np.nanmean(rate[b:b + 2 * k]):.4f} Hz, {np.nanmean(T[b:b + 2 * k]):.2f}")


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("session_dir"); ap.add_argument("run"); ap.add_argument("unit", type=int)
    main(ap.parse_args())
