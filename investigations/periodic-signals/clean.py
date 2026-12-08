"""Subtract the 300-sample clock cycle and the 20.07 Hz bursts from a block of a sorting binary.

clock: each channel's mean cycle over the block (cycles counted from frame 0), subtracted at every
cycle; with ``clock_fit``, also each cycle's least-squares multiple of that mean and of its time
derivative per tetrode, over ``fit_window`` samples after the tetrode's largest mean deflection.

bursts: peaks of the 7 to 8.6 kHz power of the detection traces, summed over channels and smoothed
over 1 ms, above the block's median plus 10 MAD and at least 30 ms apart. Each burst's snippet of the
clock-cleaned traces, ``BEFORE`` to ``AFTER`` samples around its peak, is aligned to the block's mean
burst by the shift (up to ``MAX_SHIFT``) that best matches it over all channels, twice, and the mean
burst is subtracted there.
"""

import numpy as np
import scipy.signal as ss

FS = 30000.0
CYCLE = 300
BEFORE, AFTER = 75, 120
MAX_SHIFT = 10
SOS = ss.butter(4, [7000, 8600], btype="bandpass", fs=FS, output="sos")


def clock_mean(x, start):
    """Each channel's mean cycle of ``x`` (frames x channels, first frame ``start``)."""
    off = (-start) % CYCLE
    n = (len(x) - off) // CYCLE
    return x[off:off + n * CYCLE].reshape(n, CYCLE, -1).mean(0), off


def subtract_clock(x, start, group=None, fit_window=None):
    """``x`` minus its mean cycle (and, with ``group`` and ``fit_window``, the per-cycle fit)."""
    m, off = clock_mean(x, start)
    ph = (start + np.arange(len(x))) % CYCLE
    y = x - m[ph]
    if group is None or fit_window is None:
        return y, m
    dm = np.gradient(m, axis=0)
    for g in np.unique(group):
        cs = np.flatnonzero(group == g)
        p0 = int(np.argmax(np.abs(m[:, cs]).max(1)))
        idx = (p0 - 10 + np.arange(fit_window)) % CYCLE
        A = np.stack([m[idx][:, cs].ravel(), dm[idx][:, cs].ravel()], 1)
        pinv = np.linalg.pinv(A)
        for c0 in range((idx[0] - start) % CYCLE, len(x) - fit_window, CYCLE):
            seg = y[c0:c0 + fit_window][:, cs]
            coef = pinv @ seg.ravel()
            y[c0:c0 + fit_window, cs] = seg - (A @ coef).reshape(seg.shape)
    return y, m


def burst_power(det):
    """The 7 to 8.6 kHz power of ``det`` (frames x channels), summed over channels."""
    return (ss.sosfiltfilt(SOS, det, axis=0) ** 2).sum(1)


def detect_bursts(det, lo=BEFORE + MAX_SHIFT, hi=None, power=None):
    """Burst peaks of detection traces ``det`` (frames x channels)."""
    power = burst_power(det) if power is None else power
    env = np.convolve(power, np.ones(30) / 30, "same")
    thr = np.median(env) + 10 * np.median(np.abs(env - np.median(env)))
    pk, _ = ss.find_peaks(env, height=thr, distance=int(0.03 * FS))
    hi = len(power) - AFTER - MAX_SHIFT if hi is None else hi
    return pk[(pk >= lo) & (pk < hi)]


def _shifts(snips, rounds, score):
    L = snips.shape[1] - 2 * MAX_SHIFT
    shifts = np.zeros(len(snips), int)
    for _ in range(rounds):
        cur = np.stack([snips[i, MAX_SHIFT + s:MAX_SHIFT + s + L] for i, s in enumerate(shifts)])
        ref = cur.mean(0)
        sc = np.stack([score(snips[:, MAX_SHIFT + s:MAX_SHIFT + s + L], ref) for s in range(-MAX_SHIFT, MAX_SHIFT + 1)], -1)
        shifts = sc.argmax(-1) - MAX_SHIFT
        if shifts.ndim > 1:
            shifts = np.round(np.median(shifts, 1)).astype(int)
    return shifts


def subtract_bursts(y, peaks, rounds=2, align="inband", power=None, group=None):
    """``y`` minus the mean burst at each aligned peak; returns (cleaned, template, shifts).

    ``align``: "inband", the shift that best matches the mean over all channels of ``y``;
    "envelope", the best match of the 7 to 8.6 kHz ``power`` smoothed over 0.2 ms; "median", the
    median over tetrodes (``group``) of each tetrode's best in-band shift."""
    L = BEFORE + AFTER
    win = np.arange(-BEFORE - MAX_SHIFT, AFTER + MAX_SHIFT)
    snips = y[peaks[:, None] + win[None, :]]
    if align == "inband":
        shifts = _shifts(snips, rounds, lambda a, r: np.einsum("nlc,lc->n", a, r))
    elif align == "envelope":
        env = np.convolve(power, np.ones(6) / 6, "same")
        es = env[peaks[:, None] + win[None, :]]
        shifts = _shifts(es, rounds, lambda a, r: a @ r)
    elif align == "median":
        gs = [np.flatnonzero(group == g) for g in np.unique(group)]
        shifts = _shifts(snips, rounds, lambda a, r: np.stack([np.einsum("nlc,lc->n", a[:, :, c], r[:, c]) for c in gs], 1))
    else:
        raise ValueError(align)
    cur = np.stack([snips[i, MAX_SHIFT + s:MAX_SHIFT + s + L] for i, s in enumerate(shifts)])
    tpl = cur.mean(0)
    out = y.copy()
    for p, s in zip(peaks, shifts):
        a = p - BEFORE + s
        out[a:a + L] -= tpl
    return out, tpl, shifts


def clean_block(x, det, start, group=None, fit_window=None, align="inband"):
    """``x`` (frames x channels, float) with the clock cycle and the bursts subtracted."""
    y, _ = subtract_clock(x, start, group, fit_window)
    power = burst_power(det)
    peaks = detect_bursts(det, power=power)
    if len(peaks) < 10:
        return y, peaks
    out, _, _ = subtract_bursts(y, peaks, align=align, power=power, group=group)
    return out, peaks
