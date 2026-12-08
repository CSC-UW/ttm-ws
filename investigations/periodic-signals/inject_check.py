"""How much of a spike added at a burst ttm.periodic_subtraction keeps, when the spike is added both
to the traces it cleans (`main`'s preprocessing) and to the raw detection traces, so it can move the
burst's alignment. Spikes are the mean waveforms of `main`'s units on TT4 to TT8 and TT10 to TT12 (in
the sorting binary and, median-subtracted, in the raw store), put at random burst positions offset by
-60 to +90 samples. Writes one row per spike: the share of its energy kept, whether the burst's
subtraction position moved, the offset and the tetrode; prints the same with the spike added to the
traces only, as measure.py did.
~/projects/ttm-ws/.venv/bin/python inject_check.py EXPERIMENT HOURS OUT_CSV [--seconds 120] [--n 1200] [--seed 2]"""
import argparse

import numpy as np
import pandas as pd
import spikeinterface as si
from _session import session
from ttm import periodic_subtraction as ps

NB, NA = 20, 40
CLEAR = {3, 4, 5, 6, 7, 9, 10, 11}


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
    power0 = ps.band_power(det, bur.carrier_hz, fs)
    pk0, _ = ps.burst_peaks(power0, fs, P, 85, n - 130)
    sh0 = ps._align(np.convolve(power0, np.ones(6) / 6, "same"), pk0, np.arange(len(pk0)), 75, 120, P.max_shift,
                    P.align_rounds)
    y0, _ = ps.subtract_block(x, det, start, g, sigs, fs, P, None, dg)
    rng = np.random.default_rng(a.seed)
    xi, di, inj = x.copy(), det.copy(), []
    for i in rng.choice(len(pk0), size=min(a.n, len(pk0) // 2), replace=False):
        gi, cs, wx, wd = tpls[int(rng.integers(len(tpls)))]
        t0 = int(pk0[i] + sh0[i] + rng.integers(-60, 90))
        if t0 - NB < 200 or t0 + NA > n - 200:
            continue
        xi[t0 - NB:t0 + NA, cs] += wx
        di[t0 - NB:t0 + NA, cs] += wd
        inj.append((i, t0, cs, wx, gi))
    yi, _ = ps.subtract_block(xi, di, start, g, sigs, fs, P, None, dg)
    yx, _ = ps.subtract_block(xi, det, start, g, sigs, fs, P, None, dg)
    p1 = ps.band_power(di, bur.carrier_hz, fs)
    pk1, _ = ps.burst_peaks(p1, fs, P, 85, n - 130)
    assert len(pk1) == len(pk0), "the added spikes changed the bursts found"
    sh1 = ps._align(np.convolve(p1, np.ones(6) / 6, "same"), pk1, np.arange(len(pk1)), 75, 120, P.max_shift,
                    P.align_rounds)
    pos0, pos1 = pk0 + sh0, pk1 + sh1
    rows = []
    for i, t0, cs, wx, gi in inj:
        e = (wx * wx).sum()
        sl = slice(t0 - NB, t0 + NA)
        rows.append({"tetrode": f"TT{gi + 1}", "offset": t0 - int(pos0[i]), "moved": int(pos1[i] - pos0[i]),
                     "kept": float(((yi[sl] - y0[sl])[:, cs] * wx).sum() / e),
                     "kept_traces_only": float(((yx[sl] - y0[sl])[:, cs] * wx).sum() / e)})
    df = pd.DataFrame(rows)
    df.to_csv(a.out, index=False)
    k = df.kept
    print(f"{len(df)} spikes at {len(pk0)} bursts; kept: min {k.min():.4f}, 1st percentile {k.quantile(0.01):.4f}, "
          f"median {k.median():.4f}, max {k.max():.4f}; below 0.99 {np.mean(k < 0.99):.4f}, below 0.95 "
          f"{np.mean(k < 0.95):.4f}; subtraction moved at {np.mean(df.moved != 0):.4f} of them")
    print(f"added to the traces only: min {df.kept_traces_only.min():.4f}, 1st percentile "
          f"{df.kept_traces_only.quantile(0.01):.4f}")
    print(df.nsmallest(5, "kept").to_string(index=False))


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("experiment"); ap.add_argument("hours", type=float); ap.add_argument("out")
    ap.add_argument("--seconds", type=float, default=120.0)
    ap.add_argument("--n", type=int, default=1200)
    ap.add_argument("--seed", type=int, default=2)
    main(ap.parse_args())
