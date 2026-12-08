"""The bursts' mean waveform at 1/8 sample: from 120 s of the raw store without the manifest's bad
channels, high-passed at 300 Hz, median referenced and with the 300-sample mean cycle subtracted,
bursts found as clean.py does, snippets on the 8 channels where they are largest band-passed at 5 to
12 kHz, upsampled 8 times and aligned on their mean over those channels. Prints, on the channel with
the largest mean burst: its width at half and a tenth of the envelope's height, its spectral peak, its
carrier peaks above 10 % of the largest with their heights and intervals, and the 1.5 to 2.6 kHz rms of
the burst-triggered mean over windows after the burst.
~/projects/ttm-ws/.venv/bin/python burst_shape.py EXPERIMENT START_S"""
import argparse

import numpy as np
import scipy.signal as ss
from _session import session

W, UP = 120, 8


def main(a):
    _, raw, _, _ = session(a.experiment)
    fs = raw.get_sampling_frequency()
    g = np.asarray(raw.get_property("group")).astype(int)
    start = int(a.start * fs) // 300 * 300
    n = int(120 * fs)
    x = raw.get_traces(start_frame=start, end_frame=start + n).astype(np.float32)
    hp = ss.sosfiltfilt(ss.butter(3, 300, btype="highpass", fs=fs, output="sos"), x, axis=0)
    hp -= np.median(hp, 1, keepdims=True)
    hp -= np.tile(hp.reshape(-1, 300, hp.shape[1]).mean(0), (n // 300, 1))
    b = ss.sosfiltfilt(ss.butter(4, [7000, 8600], btype="bandpass", fs=fs, output="sos"), x, axis=0)
    env = np.convolve((b ** 2).sum(1), np.ones(30) / 30, "same")
    thr = np.median(env) + 10 * np.median(np.abs(env - np.median(env)))
    pk, _ = ss.find_peaks(env, height=thr, distance=900)
    pk = pk[(pk > 3000) & (pk < n - 3000)]
    wb = ss.sosfiltfilt(ss.butter(4, [5000, 12000], btype="bandpass", fs=fs, output="sos"), hp, axis=0)
    sd = np.median(np.abs(hp), 0) / 0.6745
    best = np.argsort(np.ptp(np.stack([wb[q - W:q + W] for q in pk[:300]]).mean(0), 0) / sd)[::-1][:8]
    Su = ss.resample(np.stack([wb[q - W:q + W][:, best] for q in pk]), 2 * W * UP, axis=1)
    ref = Su.mean(0)
    L, M = Su.shape[1], 12 * UP
    for _ in range(4):
        sc = np.stack([np.einsum("nlc,lc->n", Su[:, M + s:L - M + s], ref[M:L - M]) for s in range(-M, M + 1)], 1)
        sh = sc.argmax(1) - M
        al = np.stack([np.roll(Su[i], -sh[i], axis=0) for i in range(len(Su))])
        ref = al.mean(0)
    c = int(np.argmax(np.ptp(ref, 0)))
    w = ref[:, c] / sd[best[c]]
    tt = (np.arange(len(w)) / UP - W) / fs * 1e3
    envw = np.abs(ss.hilbert(w))
    half, tenth = np.flatnonzero(envw > 0.5 * envw.max()), np.flatnonzero(envw > 0.1 * envw.max())
    F = np.fft.rfft(w * np.hanning(len(w)), n=1 << 17)
    fr = np.fft.rfftfreq(1 << 17, 1 / (fs * UP))
    mm = (fr > 3000) & (fr < 14000)
    pks, _ = ss.find_peaks(w, height=0.1 * w.max(), distance=int(0.5 * UP * fs / 9000))
    print(f"{a.experiment}, 120 s from {start / fs:.0f} s: {len(pk)} bursts, channel {raw.channel_ids[best[c]]} "
          f"(TT{g[best[c]] + 1}), mean burst {np.ptp(w):.2f} noise sd peak to peak")
    print(f"envelope width at half height {tt[half[-1]] - tt[half[0]]:.2f} ms, at a tenth "
          f"{tt[tenth[-1]] - tt[tenth[0]]:.2f} ms; spectral peak {fr[mm][np.argmax(np.abs(F[mm]))]:.0f} Hz")
    print("carrier peaks above 10 % of the largest:", len(pks), "; heights",
          np.round(w[pks] / w.max(), 2).tolist(), "; intervals (µs)", np.round(np.diff(tt[pks]) * 1000).tolist())
    shs = np.round(sh / UP).astype(int)
    bb = ss.sosfiltfilt(ss.butter(4, [1500, 2600], btype="bandpass", fs=fs, output="sos"), hp[:, best[c]])
    m = np.stack([bb[q + s - 300:q + s + 1500] for q, s in zip(pk, shs, strict=True)]).mean(0) / sd[best[c]]
    win = {"-10 to -2 ms": (-300, -60), "2 to 10 ms": (60, 300), "12 to 20 ms": (360, 600), "22 to 30 ms": (660, 900)}
    print("1.5 to 2.6 kHz rms of the burst-triggered mean (noise sd):",
          {k: round(float(np.sqrt((m[300 + lo:300 + hi] ** 2).mean())), 4) for k, (lo, hi) in win.items()})


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("experiment"); ap.add_argument("start", type=float)
    main(ap.parse_args())
