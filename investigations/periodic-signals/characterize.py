"""The 300-sample clock cycle and the 20.07 Hz bursts in a session's sorting binary.

Usage: python characterize.py SORTINGS_DIR OUT_DIR HOURS [HOURS ...] [--detect-store ZARR --drop CH [CH ...]]

SORTINGS_DIR holds `main/binary` (300 to 6000 Hz, the sort's). The bursts are detected on `hp/binary`
(high-pass only, the same frames), or on the raw store ZARR without the channels DROP when the session
has no `hp/binary`. For each 60 s block starting at HOURS (rounded down to a whole cycle):

clock: per channel, the block's mean 300-sample cycle, its peak to peak over the channel's noise
(MAD / 0.6745), and the variance left at each phase after subtracting the mean, over its median
across phases. Per tetrode, the phase where that excess is largest, and on the residuals in a
31-sample window there, the share of the window's excess variance (over the same window 150
samples later) that its first 1, 3 and 6 principal components hold.

bursts: events where the 7 to 8.6 kHz power of the detection recording, summed over channels and smoothed over
1 ms, peaks above its median plus 10 MAD, at least 30 ms apart; their intervals; and, on
`main/binary` from 2 ms before to 3 ms after each peak, aligned by cross-correlation with the mean,
the same statistics as for the cycle against snippets at random times.
"""

import json
import pathlib
import sys

import numpy as np
import pandas as pd
import scipy.signal as ss
import spikeinterface as si

FS = 30000.0
CYCLE = 300
BLOCK_S = 60.0
WIN = 15
BEFORE, AFTER = 60, 90


def noise(x):
    return np.median(np.abs(x - np.median(x, 0)), 0) / 0.6745


def excess_pcs(locked, off, ks=(1, 3, 6)):
    """Share of the excess variance of `locked` over `off` (events x dims) in its first k PCs."""
    lc = locked - locked.mean(0)
    oc = off - off.mean(0)
    el = np.linalg.eigvalsh(lc.T @ lc / len(lc))[::-1]
    eo = np.linalg.eigvalsh(oc.T @ oc / len(oc))[::-1]
    ex = el.sum() - eo.sum()
    return ex, {k: float((el[:k].sum() - eo[:k].sum()) / ex) if ex > 0 else np.nan for k in ks}


def align(snips, rounds=2, max_shift=10):
    """Shift each event (events x samples x channels, with margin) to best match the mean."""
    n, L, _ = snips.shape
    core = slice(max_shift, L - max_shift)
    shifts = np.zeros(n, int)
    for _ in range(rounds):
        cur = np.stack([snips[i, max_shift + s:L - max_shift + s] for i, s in enumerate(shifts)])
        ref = cur.mean(0)
        best = []
        for i in range(n):
            sc = [np.sum(snips[i, max_shift + s:L - max_shift + s] * ref) for s in range(-max_shift, max_shift + 1)]
            best.append(int(np.argmax(sc)) - max_shift)
        shifts = np.asarray(best)
    out = np.stack([snips[i, max_shift + s:L - max_shift + s] for i, s in enumerate(shifts)])
    return out, shifts


def main(sdir, out_dir, hours, detect_store=None, drop=()):
    out = pathlib.Path(out_dir)
    out.mkdir(parents=True, exist_ok=True)
    rec = si.load(f"{sdir}/main/binary")
    if detect_store is None:
        hp = si.load(f"{sdir}/hp/binary")
        assert list(rec.channel_ids) == list(hp.channel_ids)
    else:
        hp = si.read_zarr(detect_store)
        hp = hp.remove_channels([c for c in hp.channel_ids if str(c) in set(drop)])
    ch = np.asarray(rec.channel_ids)
    grp = np.asarray(rec.get_property("group")).astype(int)
    n = int(BLOCK_S * FS)
    sos = ss.butter(4, [7000, 8600], btype="bandpass", fs=FS, output="sos")
    rng = np.random.default_rng(0)
    chan_rows, tt_rows, burst_rows, means = [], [], [], {}
    for h in hours:
        start = int(h * 3600 * FS) // CYCLE * CYCLE
        x = rec.get_traces(start_frame=start, end_frame=start + n).astype(np.float32)
        sd = noise(x)
        cyc = x.reshape(-1, CYCLE, x.shape[1])
        m = cyc.mean(0)
        res = cyc - m
        v = res.var(0)
        base = np.median(v, 0)
        for c in range(len(ch)):
            chan_rows.append(dict(hours=h, channel=ch[c], tetrode=f"TT{grp[c] + 1}", noise=sd[c],
                                  cycle_ptp_over_noise=np.ptp(m[:, c]) / sd[c],
                                  residual_var_max_over_median=v[:, c].max() / base[c], phase_of_max=int(v[:, c].argmax())))
        means[f"cycle_{h}"] = m
        for g in np.unique(grp):
            cs = np.flatnonzero(grp == g)
            ex = ((v[:, cs] - base[cs]) / base[cs]).sum(1)
            ph = int(np.argmax(np.convolve(np.r_[ex[-WIN:], ex, ex[:WIN]], np.ones(2 * WIN + 1), "valid")))
            idx = (ph + np.arange(-WIN, WIN + 1)) % CYCLE
            idx_off = (idx + CYCLE // 2) % CYCLE
            locked = res[:, idx][:, :, cs].reshape(len(res), -1)
            off = res[:, idx_off][:, :, cs].reshape(len(res), -1)
            exv, share = excess_pcs(locked, off)
            tt_rows.append(dict(hours=h, tetrode=f"TT{g + 1}", signal="clock", phase=ph,
                                cycle_ptp_over_noise_max=float((np.ptp(m[:, cs], 0) / sd[cs]).max()),
                                window_excess_over_off=float(exv / off.var(0).sum()),
                                **{f"excess_in_{k}_pcs": s for k, s in share.items()}))
        y = hp.get_traces(start_frame=start, end_frame=start + n).astype(np.float32)
        env = (ss.sosfiltfilt(sos, y, axis=0) ** 2).sum(1)
        env = np.convolve(env, np.ones(30) / 30, "same")
        thr = np.median(env) + 10 * np.median(np.abs(env - np.median(env)))
        pk, _ = ss.find_peaks(env, height=thr, distance=int(0.03 * FS))
        pk = pk[(pk > BEFORE + 20) & (pk < n - AFTER - 20)]
        ivl = np.diff(pk) / FS * 1e3
        M = 10
        snips = np.stack([x[p - BEFORE - M:p + AFTER + M] for p in pk])
        al, shifts = align(snips, max_shift=M)
        rnd = rng.integers(BEFORE + M, n - AFTER - M, size=len(pk))
        rs = np.stack([x[p - BEFORE:p + AFTER] for p in rnd])
        bm = al.mean(0)
        means[f"burst_{h}"] = bm
        bv = al.var(0)
        rv = rs.var(0)
        burst_rows.append(dict(hours=h, n_bursts=len(pk), per_s=len(pk) / BLOCK_S,
                               share_intervals_48_52ms=float(np.mean((ivl >= 48) & (ivl <= 52))) if len(ivl) else np.nan,
                               median_interval_ms=float(np.median(ivl)) if len(ivl) else np.nan,
                               shift_sd_samples=float(shifts.std())))
        for g in np.unique(grp):
            cs = np.flatnonzero(grp == g)
            exv, share = excess_pcs(al[:, :, cs].reshape(len(al), -1), rs[:, :, cs].reshape(len(rs), -1))
            tt_rows.append(dict(hours=h, tetrode=f"TT{g + 1}", signal="bursts", phase=np.nan,
                                cycle_ptp_over_noise_max=float((np.ptp(bm[:, cs], 0) / sd[cs]).max()),
                                window_excess_over_off=float(exv / rv[:, cs].sum()),
                                burst_var_over_random_max=float((bv[:, cs] / rv[:, cs]).max()),
                                **{f"excess_in_{k}_pcs": s for k, s in share.items()}))
    pd.DataFrame(chan_rows).round(3).to_csv(out / "channels.csv", index=False)
    pd.DataFrame(tt_rows).round(3).to_csv(out / "tetrodes.csv", index=False)
    pd.DataFrame(burst_rows).round(3).to_csv(out / "bursts.csv", index=False)
    np.savez(out / "means.npz", channel_ids=ch, group=grp, **means)
    (out / "args.json").write_text(json.dumps({"sortings_dir": sdir, "hours": hours, "detect_store": detect_store,
                                               "drop": list(drop)}) + "\n")


if __name__ == "__main__":
    import argparse

    ap = argparse.ArgumentParser()
    ap.add_argument("sdir"); ap.add_argument("out"); ap.add_argument("hours", nargs="+", type=float)
    ap.add_argument("--detect-store", default=None); ap.add_argument("--drop", nargs="*", default=[])
    a = ap.parse_args()
    main(a.sdir, a.out, a.hours, a.detect_store, a.drop)
