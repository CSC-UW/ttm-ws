"""What clean.py leaves of the clock cycle and the bursts, and what it takes of injected spikes.

Usage: python measure.py SORTINGS_DIR OUT_CSV HOURS [HOURS ...] [--detect-store ZARR --drop CH ...]
       [--block-s S] [--n-inject N]

Per block of BLOCK_S seconds at HOURS and per tetrode, for the binary as sorted (raw), with the mean
cycle subtracted (clock) or with the per-cycle fit too (clock_fit), each then with the bursts
subtracted (+bursts, aligned in band over all channels; for clock also aligned on the 7 to 8.6 kHz
envelope, +bursts_envelope, or by the median of the tetrodes' shifts, +bursts_median):
- clock_excess: variance of a 31-sample window at the tetrode's locked phase (found on raw) over the
  same window 150 samples later, minus 1;
- burst_ptp: peak to peak of the mean burst (aligned as clean.py aligns it on raw) over the noise;
- cross_clock, cross_burst, cross_other: troughs below -4.5 noise (noise = MAD / 0.6745 of raw, on any
  channel of the tetrode, 1 ms apart) per second within 10 samples before to 90 after the locked
  phase, within -2.5 to 4 ms of a burst, and elsewhere, each over the time those spans cover.
Injected spikes: N templates of units of `main/analyzer.zarr` on the tetrodes with clear units
(TT4 to TT8, TT10 to TT12), a third at random times, a third in a burst's span and a third in the
locked window; `retained` is the cleaned difference's projection on the template over the template's
energy, for each variant.
"""

import argparse
import pathlib

import numpy as np
import pandas as pd
import spikeinterface as si

import clean as cl

CLEAR = {3, 4, 5, 6, 7, 9, 10, 11}


def noise(x):
    return np.median(np.abs(x - np.median(x, 0)), 0) / 0.6745


def troughs(x, sd, cs, thr=4.5):
    z = (x[:, cs] / sd[cs]).min(1)
    below = np.flatnonzero(z < -thr)
    if below.size == 0:
        return below
    keep = [below[0]]
    for b in below[1:]:
        if b - keep[-1] > 30:
            keep.append(b)
    return np.asarray(keep)


def variants(x, det, start, grp):
    y_clock, _ = cl.subtract_clock(x, start)
    y_fit, _ = cl.subtract_clock(x, start, grp, fit_window=100)
    power = cl.burst_power(det)
    peaks = cl.detect_bursts(det, power=power)
    out = {"raw": x, "clock": y_clock, "clock_fit": y_fit}
    for name, y in (("raw", x), ("clock", y_clock), ("clock_fit", y_fit)):
        out[f"{name}+bursts"] = cl.subtract_bursts(y, peaks)[0]
    for align in ("envelope", "median"):
        out[f"clock+bursts_{align}"] = cl.subtract_bursts(y_clock, peaks, align=align, power=power, group=grp)[0]
    return out, peaks


def main(a):
    rec = si.load(f"{a.sdir}/main/binary")
    det_rec = si.load(f"{a.sdir}/hp/binary") if a.detect_store is None else si.read_zarr(a.detect_store)
    if a.detect_store is not None:
        det_rec = det_rec.remove_channels([c for c in det_rec.channel_ids if str(c) in set(a.drop)])
    grp = np.asarray(rec.get_property("group")).astype(int)
    gain = rec.get_channel_gains()
    az = si.load_sorting_analyzer(f"{a.sdir}/main/analyzer.zarr", load_extensions=False)
    tpl = az.get_extension("templates").get_data(operator="average")
    ugrp = np.asarray(az.sorting.get_property("group")).astype(int)
    mua = np.asarray(az.sorting.get_property("is_mua")).astype(bool)
    pool = [i for i in range(len(ugrp)) if ugrp[i] in CLEAR and not mua[i]]
    nb = az.get_extension("templates").nbefore
    rng = np.random.default_rng(0)
    n = int(a.block_s * cl.FS)
    rows, inj_rows = [], []
    for h in a.hours:
        start = int(h * 3600 * cl.FS) // cl.CYCLE * cl.CYCLE
        x = rec.get_traces(start_frame=start, end_frame=start + n).astype(np.float32)
        det = det_rec.get_traces(start_frame=start, end_frame=start + n).astype(np.float32)
        sd = noise(x)
        vs, peaks = variants(x, det, start, grp)
        _, _, shifts = cl.subtract_bursts(vs["clock"], peaks)
        ph = (start + np.arange(n)) % cl.CYCLE
        m, _ = cl.clock_mean(x, start)
        p0 = {g: int(np.argmax(np.abs(m[:, grp == g]).max(1))) for g in np.unique(grp)}
        in_burst = np.zeros(n, bool)
        for p, s in zip(peaks, shifts):
            in_burst[max(0, p + s - 75):p + s + 120] = True
        for g in np.unique(grp):
            cs = np.flatnonzero(grp == g)
            in_clock = ((ph - p0[g] + 10) % cl.CYCLE) < 100
            idx = (p0[g] + np.arange(-15, 16)) % cl.CYCLE
            for name, y in vs.items():
                cyc = y[(-start) % cl.CYCLE:][: (n // cl.CYCLE - 1) * cl.CYCLE].reshape(-1, cl.CYCLE, y.shape[1])
                res = cyc - cyc.mean(0)
                lv = res[:, idx][:, :, cs].var(0).sum()
                ov = res[:, (idx + 150) % cl.CYCLE][:, :, cs].var(0).sum()
                al = np.stack([y[p + s - 75:p + s + 120] for p, s in zip(peaks, shifts)])
                bm = al.mean(0)
                tr = troughs(y, sd, cs)
                rows.append(dict(hours=h, tetrode=f"TT{g + 1}", variant=name, clock_excess=lv / ov - 1,
                                 burst_ptp=float((np.ptp(bm[:, cs], 0) / sd[cs]).max()),
                                 cross_clock=np.sum(in_clock[tr]) / (in_clock.sum() / cl.FS),
                                 cross_burst=np.sum(in_burst[tr]) / (in_burst.sum() / cl.FS),
                                 cross_other=np.sum(~in_clock[tr] & ~in_burst[tr]) / ((~in_clock & ~in_burst).sum() / cl.FS)))
        # injections
        L = tpl.shape[1]
        times = []
        for k in range(a.n_inject):
            kind = ("random", "burst", "clock")[k % 3]
            u = pool[int(rng.integers(len(pool)))]
            if kind == "random":
                t0 = int(rng.integers(2000, n - 2000))
            elif kind == "burst":
                i = int(rng.integers(len(peaks)))
                t0 = int(peaks[i] + shifts[i] + rng.integers(-60, 90))
            else:
                t0 = int(rng.integers(10, n // cl.CYCLE - 10)) * cl.CYCLE + (p0[ugrp[u]] - start) % cl.CYCLE + int(rng.integers(-5, 40))
            times.append((kind, t0, u))
        xi = x.copy()
        used = []
        for kind, t0, u in sorted(times, key=lambda r: r[1]):
            if used and t0 - used[-1][1] < 2 * L:
                continue
            a0 = t0 - nb
            if a0 < 2000 or a0 + L > n - 2000:
                continue
            xi[a0:a0 + L] += tpl[u] / gain[None, :]
            used.append((kind, t0, u))
        vi, _ = variants(xi, det, start, grp)
        for kind, t0, u in used:
            a0 = t0 - nb
            w = tpl[u] / gain[None, :]
            e = float((w * w).sum())
            row = dict(hours=h, kind=kind, unit=int(az.unit_ids[u]), tetrode=f"TT{ugrp[u] + 1}")
            for name in vs:
                d = vi[name][a0:a0 + L] - vs[name][a0:a0 + L]
                row[name] = float((d * w).sum() / e)
            inj_rows.append(row)
    df = pd.DataFrame(rows).round(4)
    df.to_csv(a.out, index=False)
    inj = pd.DataFrame(inj_rows).round(4)
    inj.to_csv(pathlib.Path(a.out).with_name(pathlib.Path(a.out).stem + "_inject.csv"), index=False)


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("sdir"); ap.add_argument("out"); ap.add_argument("hours", nargs="+", type=float)
    ap.add_argument("--detect-store", default=None); ap.add_argument("--drop", nargs="*", default=[])
    ap.add_argument("--block-s", type=float, default=120.0); ap.add_argument("--n-inject", type=int, default=300)
    main(ap.parse_args())
