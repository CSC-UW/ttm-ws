"""Synthetic EMG (per_window) from different tetrode sets on sampled windows of one session.

Args: store, slice_table.csv, out prefix, bad channels (comma list or -), then windows as start:dur (s).
One channel per tetrode: the first not in the bad list. Writes <out>_emg.parquet (20 Hz EMG per set and
window) and <out>_bandcorr.npz (16x16 correlation of 300-600 Hz signals per 1 s, averaged per window).
"""
import sys

import dask.array as da
import numpy as np
import pandas as pd
import scipy.signal as ss
import spikeinterface as si
import xarray as xr
import zarr
from ecephys.xrsig import core as xrsig
from joblib import Parallel, delayed

STORE, SLICE, OUT, BAD = sys.argv[1:5]
WINS = [tuple(float(v) for v in w.split(":")) for w in sys.argv[5:]]
bad = set() if BAD == "-" else set(BAD.split(","))
SETS = {"TT1_8_16": ("TT1", "TT8", "TT16"), "TT5_8_12": ("TT5", "TT8", "TT12"),
        "TT6_9_11": ("TT6", "TT9", "TT11"), "TT7_10_12": ("TT7", "TT10", "TT12"),
        "TT2_3_13": ("TT2", "TT3", "TT13")}

rec = si.read_zarr(STORE)
fs = float(rec.sampling_frequency)
tet = np.asarray(rec.get_property("tetrode"))
ids = np.asarray(rec.channel_ids).astype(str)
gains = np.asarray(rec.get_property("gain_to_uV")).astype("float32")
TTS = [f"TT{i}" for i in range(1, 17)]
cols = [int(next(j for j in np.flatnonzero(tet == t) if ids[j] not in bad)) for t in TTS]
print({t: ids[c] for t, c in zip(TTS, cols)}, flush=True)
row = pd.read_csv(SLICE).iloc[0]


def one(start, dur):
    z = zarr.open(STORE, mode="r")
    s0 = int(row.start_sample) + int(start * fs)
    x = da.from_zarr(z["traces_seg0"])[s0:s0 + int(dur * fs)][:, cols].compute().astype("float32") * gains[cols]
    t = row.t_start + start + np.arange(x.shape[0]) / fs
    arr = xr.DataArray(x, dims=("time", "channel"), coords={"time": t, "channel": TTS}, attrs={"fs": fs})
    dec = xrsig.decimate_timeseries(arr, q=20).load()
    out = {}
    for name, s in SETS.items():
        e = xrsig.synthetic_emg(dec.sel(channel=list(s)), emg_kwargs={"method": "per_window"})
        out[name] = e.values
        tt = e.time.values
    df = pd.DataFrame(out)
    df.insert(0, "time", tt)
    df.insert(0, "win_start", start)
    sos = ss.butter(4, [300, 600], btype="band", fs=dec.attrs["fs"], output="sos")
    y = ss.sosfiltfilt(sos, dec.values, axis=0)
    n = int(dec.attrs["fs"])
    segs = y[: (y.shape[0] // n) * n].reshape(-1, n, y.shape[1])
    C = np.mean([np.corrcoef(sg.T) for sg in segs], axis=0)
    rms = np.sqrt(np.mean(y ** 2, axis=0))
    return df, C, rms


res = Parallel(n_jobs=8)(delayed(one)(s, d) for s, d in WINS)
pd.concat([r[0] for r in res], ignore_index=True).to_parquet(f"{OUT}_emg.parquet")
np.savez(f"{OUT}_bandcorr.npz", C=np.stack([r[1] for r in res]), rms=np.stack([r[2] for r in res]),
         wins=np.array(WINS), tetrodes=np.array(TTS), channels=ids[cols])
print("done", flush=True)
