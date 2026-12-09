"""The 7 to 8.6 kHz burst train in one raw Open Ephys acquisition at any rate, read from its
continuous.dat: peaks found as acquisition_probe.py finds them, their median interval, the share of
intervals within 2 ms of it and the rate from those, the two largest peaks of the envelope's spectrum
from 5 to 25 Hz, and the bursts' shape from incoherent means (so the carrier does not cancel): the
burst-triggered mean of 5 to 12 kHz power on each channel over its median, the channels where it is
largest, its width at half and a tenth of its height on the largest, and the peak of the mean power
spectrum of the bursts there. With --counts, the peaks in each second of the block; with
--intervals, the most common intervals in samples.
~/projects/ttm-ws/.venv/bin/python train_probe.py "LABEL|RECORDING_DIR|START_S" [...] [--duration 60] [--counts] [--intervals]"""
import argparse
import json
import os

import numpy as np
import scipy.signal as ss

FS = 30000.0
HALF = 120


def probe(label, recdir, t_s, dur, counts, intervals):
    cont = os.path.join(recdir, "continuous")
    nd = next(d for d in os.listdir(cont) if d.endswith("acquisition_board"))
    with open(os.path.join(recdir, "structure.oebin")) as fh:
        ob = json.load(fh)
    ent = next(e for e in ob["continuous"] if e["folder_name"].rstrip("/") == nd)
    nch = ent["num_channels"]
    names = [c["channel_name"] for c in ent["channels"]]
    raw = np.memmap(os.path.join(cont, nd, "continuous.dat"), dtype="<i2", mode="r").reshape(-1, nch)
    n = raw.shape[0]
    a = int(min(t_s * FS, max(0, n - dur * FS - 1)))
    e = int(min(n, a + dur * FS))
    x = np.asarray(raw[a:e, : min(64, nch)]).astype(np.float32)
    imu = any("IMU" in d for d in os.listdir(cont))
    print(f"== {label} {recdir}\n   {n / FS / 3600:.2f} h, plugin {ob.get('GUI version')}, IMU stream {imu}, "
          f"block {a / FS:.0f}-{e / FS:.0f} s")
    p = (ss.sosfiltfilt(ss.butter(4, [7000, 8600], btype="bandpass", fs=FS, output="sos"), x, axis=0) ** 2).sum(1)
    env = np.convolve(p, np.ones(30) / 30, "same")
    thr = np.median(env) + 10 * np.median(np.abs(env - np.median(env)))
    pk, _ = ss.find_peaks(env, height=thr, distance=900)
    d = np.diff(pk)
    if len(d) < 10:
        print(f"   {len(pk)} peaks")
        return
    med = float(np.median(d))
    near = np.abs(d - med) < 60
    print(f"   {len(pk)} peaks ({len(pk) / dur:.2f}/s); median interval {med / FS * 1e3:.2f} ms, "
          f"{near.mean():.3f} within 2 ms of it, rate from those {FS / d[near].mean():.4f} Hz")
    ed = env[: len(env) // 30 * 30].reshape(-1, 30).mean(1)
    f, P = ss.periodogram(ed - ed.mean(), fs=1000.0, window="hann")
    m = (f > 5) & (f < 25)
    pkf, _ = ss.find_peaks(P[m])
    top = pkf[np.argsort(P[m][pkf])[::-1][:2]]
    print("   envelope spectrum 5-25 Hz, largest peaks: "
          + ", ".join(f"{f[m][j]:.3f} Hz ({P[m][j] / np.median(P[m]):.0f} x median)" for j in top))
    if intervals:
        v, k = np.unique(d, return_counts=True)
        print("   most common intervals (samples: count):", {int(i): int(j) for i, j in sorted(zip(v, k), key=lambda t: -t[1])[:6]})
    if counts:
        print("   peaks per second:", np.bincount(pk // int(FS), minlength=int(dur)).tolist())
    b = ss.sosfiltfilt(ss.butter(4, [5000, 12000], btype="bandpass", fs=FS, output="sos"), x, axis=0)
    ok = pk[(pk > HALF) & (pk < len(b) - HALF)]
    snip = np.stack([b[k - HALF : k + HALF] for k in ok])
    pw = (snip**2).mean(0)
    base = np.median(b**2, 0)
    ratio = pw.max(0) / base
    o = np.argsort(ratio)[::-1]
    c = o[0]
    envc = np.convolve(pw[:, c] - base[c], np.ones(6) / 6, "same")
    hi = envc.max()
    w = {q: np.flatnonzero(envc > q * hi) for q in (0.5, 0.1)}
    fs_, S = ss.periodogram(snip[:, :, c], fs=FS, window="hann", axis=1)
    S = S.mean(0)
    band = (fs_ > 5000) & (fs_ < 12000)
    print(f"   burst power over median, largest: {[(names[i], round(float(ratio[i]), 1)) for i in o[:6]]}; "
          f"median over channels {np.median(ratio):.1f}")
    print(f"   on {names[c]}: width {(w[0.5][-1] - w[0.5][0] + 1) / FS * 1e3:.2f} ms at half, "
          f"{(w[0.1][-1] - w[0.1][0] + 1) / FS * 1e3:.2f} ms at a tenth; spectral peak "
          f"{fs_[band][np.argmax(S[band])]:.0f} Hz (resolution {fs_[1]:.0f} Hz)")


def main(a):
    for spec in a.acquisitions:
        label, recdir, t_s = spec.split("|")
        probe(label, recdir, float(t_s), a.duration, a.counts, a.intervals)


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("acquisitions", nargs="+")
    ap.add_argument("--duration", type=float, default=60.0)
    ap.add_argument("--counts", action="store_true")
    ap.add_argument("--intervals", action="store_true")
    main(ap.parse_args())
