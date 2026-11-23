"""A refractory rule across the units of a tetrode, applied to a finished carry's accepted spikes, for score.py.

Two accepted spikes of different units of one tetrode within WINDOW samples of each other: the one with the lower
snr (the carry's saved score) is given reason 6. Pairs are resolved between neighbours in time, repeated until none
is left. Reasons come from RUN_DIR's carry or, with --base TAG, from OUT/replay/TAG (readmit_floors.py); snr always
from RUN_DIR. The templates stay the run's. Writes OUT/replay/<TAG>/carry like readmit_floors.py.
~/projects/ttm-ws/.venv/bin/python group_refractory.py RUN_DIR TAG [--base TAG] [--window 15]"""
import argparse
import glob
import json
import os
import shutil
import sys

sys.dont_write_bytecode = True

import numpy as np

import hyb

REASON_GROUP = 6


def resolve(frames, units, snr, window):
    """Mask of spikes to keep, frames sorted."""
    keep = np.ones(len(frames), bool)
    while True:
        idx = np.flatnonzero(keep)
        f, u, s = frames[idx], units[idx], snr[idx]
        c = (np.diff(f) <= window) & (u[1:] != u[:-1])
        if not c.any():
            return keep
        i = np.flatnonzero(c)
        lose = np.where(s[i] >= s[i + 1], i + 1, i)
        keep[idx[np.unique(lose)]] = False


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("run")
    ap.add_argument("tag")
    ap.add_argument("--base", default=None)
    ap.add_argument("--window", type=int, default=15)
    a = ap.parse_args()
    out = f"{hyb.OUT}/replay/{a.tag}/carry"
    os.makedirs(out, exist_ok=True)
    src = f"{hyb.OUT}/replay/{a.base}/carry" if a.base else f"{a.run}/carry"
    dropped = 0
    for f in sorted(glob.glob(f"{a.run}/carry/spikes_w*.npz")):
        w = os.path.basename(f)[8:10]
        z = np.load(f)
        zr = np.load(f"{src}/spikes_w{w}.npz")
        assert np.array_equal(zr["frame"], z["frame"]) and np.array_equal(zr["unit"], z["unit"])
        reason = zr["reason"].copy()
        bk = np.load(f"{a.run}/carry/bankin_w{w}.npz")
        gmap = dict(zip(bk["ids"].tolist(), bk["group"].tolist()))
        grp = np.array([gmap[u] for u in z["unit"]])
        for g in np.unique(grp):
            m = np.flatnonzero((grp == g) & (reason == 0))
            o = m[np.argsort(z["frame"][m], kind="stable")]
            keep = resolve(z["frame"][o], z["unit"][o], np.nan_to_num(z["snr"][o], nan=-np.inf), a.window)
            reason[o[~keep]] = REASON_GROUP
            dropped += int((~keep).sum())
        np.savez(f"{out}/spikes_w{w}.npz", frame=z["frame"], unit=z["unit"], reason=reason)
        for k in ("bankin", "bank"):
            shutil.copy(f"{a.run}/carry/{k}_w{w}.npz", out)
    json.dump(dict(run=a.run, base=a.base, group_refractory_window=a.window), open(f"{hyb.OUT}/replay/{a.tag}/replay.json", "w"))
    print(f"{a.tag}: {dropped:,} accepted spikes given reason {REASON_GROUP}", flush=True)


if __name__ == "__main__":
    main()
