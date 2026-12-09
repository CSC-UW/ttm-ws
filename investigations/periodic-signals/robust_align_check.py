"""Whether aligning the bursts on the tetrodes' 7 to 8.6 kHz power taken separately keeps more of a
spike that is also in the detection traces, and leaves as little of the bursts, as aligning on the
power summed over all channels (ttm.periodic_subtraction). Alignments, each on the power smoothed
over `align_smooth_ms`:
- sum: the power summed over channels, as the library aligns;
- shift_median: each tetrode's bursts aligned on its own power, and each burst moved by the median of
  the tetrodes' shifts (the lower median when the count is even);
- power_median: the median over tetrodes of each tetrode's power over its median in the block;
- trim1.5, trim2, trim3: the power summed over tetrodes, leaving out at each burst the tetrodes whose
  power summed over the burst's window (with the shifts) is over 1.5, 2 or 3 times their median over
  the block's bursts.
On one block of `main/binary` (with the raw store as detection traces, no bad periods), per tetrode:
the 7 to 8.6 kHz power at the bursts over its median, and the rms left in the burst window over the
noise after each alignment's subtraction. Then spikes added as in inject_check.py, the same ones for
each alignment, to the traces and the detection traces: the share of each spike's energy kept and
whether its burst's subtraction moved. Asserts that the sum alignment here gives
ttm.periodic_subtraction.subtract_block's output.
~/projects/ttm-ws/.venv/bin/python robust_align_check.py EXPERIMENT HOURS OUT_PREFIX [--seconds 120]
    [--n 1200] [--seed 2]
Writes OUT_PREFIX_tetrodes.csv and OUT_PREFIX_inject.csv."""
import argparse

import numpy as np
import pandas as pd
import scipy.signal as ss
import spikeinterface as si
from ttm import periodic_subtraction as ps

from _session import session

NB, NA = 20, 40
CLEAR = {3, 4, 5, 6, 7, 9, 10, 11}
ALIGNS = ("sum", "shift_median", "power_median", "trim1.5", "trim2", "trim3")


def channel_power(det, band, fs, order):
    b = ss.sosfiltfilt(ss.butter(order, list(band), btype="bandpass", fs=fs, output="sos"), det, axis=0)
    return b * b


def tetrode_power(cp, dg):
    tets = np.unique(dg)
    return np.stack([cp[:, dg == t].sum(1) for t in tets], 1), tets


def align_rows(E, ref_rows, L, shift, rounds):
    """ttm.periodic_subtraction._align on rows E (bursts x window) given directly."""
    shifts = np.zeros(len(E), np.int64)
    rows = np.arange(len(E))
    for _ in range(rounds):
        cur = E[rows[:, None], shift + shifts[:, None] + np.arange(L)[None, :]]
        ref = cur[ref_rows].mean(0)
        sc = np.stack([E[:, shift + s:shift + s + L] @ ref for s in range(-shift, shift + 1)], -1)
        shifts = sc.argmax(-1) - shift
    return shifts


TRIMMED = {}


def subtract(x, det, start, g, dg, sigs, fs, P, align):
    """subtract_block without bad periods, with the bursts aligned by ``align``; returns the cleaned
    traces, the kept peaks and the subtraction starts."""
    y = np.array(x, np.float32, copy=True)
    n = len(y)
    for s in sigs:
        if s.period_samples is not None:
            m = ps.clock_mean(y, start, s.period_samples, None, P.min_cycles)
            y -= m[(start + np.arange(n)) % s.period_samples]
    s = next(s for s in sigs if s.carrier_hz is not None)
    cp = channel_power(det, s.carrier_hz, fs, P.filter_order)
    power = cp.sum(1)
    before, after = ps._samples(s.window_ms[0], fs), ps._samples(s.window_ms[1], fs)
    S, L = P.max_shift, before + after
    peaks, _ = ps.burst_peaks(power, fs, P, before + S, n - after - S)
    prev, nxt = ps.train_neighbours(peaks, fs, s.freq_hz, P.train_tolerance_ms)
    peaks = peaks[prev | nxt]
    ka = max(1, ps._samples(P.align_smooth_ms, fs))
    sm = lambda v: np.convolve(v, np.ones(ka) / ka, "same")
    rows = np.arange(peaks.size)
    if align == "sum":
        shifts = ps._align(sm(power), peaks, rows, before, after, S, P.align_rounds)
    else:
        T, _ = tetrode_power(cp, dg)
        if align == "shift_median":
            sh = np.stack([ps._align(sm(T[:, k]), peaks, rows, before, after, S, P.align_rounds)
                           for k in range(T.shape[1])], 1)
            shifts = np.sort(sh, 1)[:, (sh.shape[1] - 1) // 2]
        elif align == "power_median":
            shifts = ps._align(sm(np.median(T / np.median(T, 0), 1)), peaks, rows, before, after, S,
                               P.align_rounds)
        else:
            c = float(align[4:])
            win = np.arange(-before - S, after + S)
            Et = np.stack([sm(T[:, k])[peaks[:, None] + win[None, :]] for k in range(T.shape[1])], 2)
            e = Et.sum(1)
            drop = e > c * np.median(e, 0)
            TRIMMED[align] = drop
            shifts = align_rows((Et * ~drop[:, None, :]).sum(2), rows, L, S, P.align_rounds)
    starts = peaks - before + shifts
    Y = y[starts[:, None] + np.arange(L)[None, :]]
    tpl = np.zeros((L, y.shape[1]), np.float32)
    for t in np.unique(g):
        c = np.flatnonzero(g == t)
        tpl[:, c] = Y[:, :, c].mean(0)
    for a in starts:
        y[a:a + L] -= tpl
    return y, peaks, starts


def main(a):
    exp, raw, _, signals = session(a.experiment)
    run = exp.sorting_dir("main", subdir="sortings_carry")
    rec = si.load(run / "binary")
    fs = rec.get_sampling_frequency()
    g = np.asarray(rec.get_property("group")).astype(int)
    dg = np.asarray(raw.get_property("group")).astype(int)
    srt = si.load(run / "sorting")
    ug = np.asarray(srt.get_property("group")).astype(int)
    start = int(a.hours * 3600 * fs) // 300 * 300
    n = int(a.seconds * fs)
    x = rec.get_traces(start_frame=start, end_frame=start + n, return_in_uV=False).astype(np.float32)
    det = raw.get_traces(start_frame=start, end_frame=start + n).astype(np.float32)
    sigs = [s for s in signals if s.subtractable]
    bur = next(s for s in sigs if s.carrier_hz is not None)
    P = ps.SubtractionParams()
    L = ps._samples(bur.window_ms[0], fs) + ps._samples(bur.window_ms[1], fs)

    ref, _ = ps.subtract_block(x, det, start, g, sigs, fs, P, None, dg)
    out = {k: subtract(x, det, start, g, dg, sigs, fs, P, k) for k in ALIGNS}
    np.testing.assert_allclose(out["sum"][0], ref, atol=1e-3)
    peaks = out["sum"][1]
    assert all(np.array_equal(out[k][1], peaks) for k in ALIGNS)
    assert np.array_equal(subtract(x, det, start, g, dg, sigs, fs, P, "trim1e12")[2], out["sum"][2])

    T, tets = tetrode_power(channel_power(det, bur.carrier_hz, fs, P.filter_order), dg)
    ka = max(1, ps._samples(P.align_smooth_ms, fs))
    Ts = np.stack([np.convolve(T[:, k], np.ones(ka) / ka, "same") for k in range(T.shape[1])], 1)
    snr = Ts[peaks].mean(0) / np.median(Ts, 0)
    y0 = x - ps.clock_mean(x, start, 300, None, P.min_cycles)[(start + np.arange(n)) % 300]
    noise = np.median(np.abs(y0), 0) / 0.6745
    rows = []
    for k in ALIGNS:
        y, _, st = out[k]
        R = y[st[:, None] + np.arange(L)[None, :]]
        d = st - out["sum"][2]
        for j, t in enumerate(np.unique(g)):
            c = g == t
            rows.append({"alignment": k, "tetrode": f"TT{t + 1}",
                         "carrier_power_at_bursts_over_median": float(snr[list(tets).index(t)]) if t in tets
                         else np.nan,
                         "residual_rms_sd": float(np.sqrt((R[:, :, c] ** 2).mean()) / noise[c].mean()),
                         "moved_from_sum": float(np.mean(d != 0)), "moved_2_or_more": float(np.mean(np.abs(d) > 1))})
    T_df = pd.DataFrame(rows)
    trimmed = {k: (float(v.any(1).mean()), float(v.mean())) for k, v in TRIMMED.items()}
    T_df.insert(0, "hours", a.hours)
    T_df.to_csv(f"{a.out}_tetrodes.csv", index=False)

    tpls = []
    for k, u in enumerate(srt.unit_ids):
        if ug[k] not in CLEAR:
            continue
        st = srt.get_unit_spike_train(u, start_frame=start + 100, end_frame=start + n - 100) - start
        if len(st) < 300:
            continue
        st = st[:3000]
        cs = np.flatnonzero(g == ug[k])
        wx = np.stack([x[s - NB:s + NA][:, cs] for s in st]).mean(0)
        sn = np.stack([det[s - NB:s + NA][:, cs] for s in st])
        wd = (sn - np.median(sn, axis=1, keepdims=True)).mean(0)
        tpls.append((ug[k], cs, wx, wd - wd[:5].mean(0)))
    rng = np.random.default_rng(a.seed)
    st0 = out["sum"][2]
    xi, di, inj = x.copy(), det.copy(), []
    for i in rng.choice(len(peaks), size=min(a.n, len(peaks) // 2), replace=False):
        gi, cs, wx, wd = tpls[int(rng.integers(len(tpls)))]
        t0 = int(st0[i] + ps._samples(bur.window_ms[0], fs) + rng.integers(-60, 90))
        if t0 - NB < 200 or t0 + NA > n - 200:
            continue
        xi[t0 - NB:t0 + NA, cs] += wx
        di[t0 - NB:t0 + NA, cs] += wd
        inj.append((i, t0, cs, wx, gi))
    rows = []
    for k in ALIGNS:
        y0k, _, s0 = out[k]
        yi, pk1, s1 = subtract(xi, di, start, g, dg, sigs, fs, P, k)
        assert pk1.size == peaks.size, "the added spikes changed the bursts found"
        for i, t0, cs, wx, gi in inj:
            sl = slice(t0 - NB, t0 + NA)
            rows.append({"alignment": k, "tetrode": f"TT{gi + 1}", "offset": t0 - int(s0[i]),
                         "moved": int(s1[i] - s0[i]),
                         "kept": float(((yi[sl] - y0k[sl])[:, cs] * wx).sum() / (wx * wx).sum())})
    I_df = pd.DataFrame(rows)
    I_df.insert(0, "hours", a.hours)
    I_df.to_csv(f"{a.out}_inject.csv", index=False)

    pd.set_option("display.width", 200)
    print(f"{a.experiment} at {a.hours} h: {peaks.size} bursts, {len(inj)} spikes added")
    print(T_df.pivot(index="tetrode", columns="alignment", values="residual_rms_sd").round(4)
          .assign(power_over_median=T_df[T_df.alignment == "sum"].set_index("tetrode")
                  .carrier_power_at_bursts_over_median.round(2)).to_string())
    print(T_df.groupby("alignment")[["moved_from_sum", "moved_2_or_more"]].first().round(4).to_string())
    for k, (b, t) in trimmed.items():
        print(f"{k}: a tetrode left out at {b:.4f} of the bursts, {t:.4f} of burst-tetrodes")
    for k in ALIGNS:
        d = I_df[I_df.alignment == k]
        print(f"{k}: kept min {d.kept.min():.4f}, median {d.kept.median():.4f}, max {d.kept.max():.4f}; "
              f"below 0.99 {np.mean(d.kept < 0.99):.4f}, above 1.01 {np.mean(d.kept > 1.01):.4f}; "
              f"moved {np.mean(d.moved != 0):.4f}")


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("experiment"); ap.add_argument("hours", type=float); ap.add_argument("out")
    ap.add_argument("--seconds", type=float, default=120.0)
    ap.add_argument("--n", type=int, default=1200)
    ap.add_argument("--seed", type=int, default=2)
    main(ap.parse_args())
