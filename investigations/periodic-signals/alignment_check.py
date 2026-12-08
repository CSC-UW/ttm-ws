"""Whether aligning each burst on the 7 to 8.6 kHz band of the traces, within 3 samples of where the
power envelope puts it, leaves less of the bursts than the envelope alone, on one 60 s block of
`main`'s preprocessing with the mean cycle subtracted: the share of bursts at each refined shift, and
per tetrode the rms left in the burst window after subtracting each alignment's mean burst.
~/projects/ttm-ws/.venv/bin/python alignment_check.py EXPERIMENT BLOCK_START_S OUT_CSV"""
import argparse

import numpy as np
import pandas as pd
import scipy.signal as ss
from _session import session
from ttm import periodic_subtraction as ps


def main(a):
    _, raw, pp, signals = session(a.experiment)
    bur = next(s for s in signals if s.carrier_hz is not None)
    fs = pp.get_sampling_frequency()
    P = ps.SubtractionParams()
    start = int(a.block * fs) // 1_800_000 * 1_800_000 - 3000
    end = start + 1_806_000
    x = pp.get_traces(start_frame=start, end_frame=end).astype(np.float32)
    det = raw.get_traces(start_frame=start, end_frame=end).astype(np.float32)
    groups = np.asarray(pp.get_property("group")).astype(int)
    y = x - ps.clock_mean(x, start, 300)[(start + np.arange(len(x))) % 300]
    power = ps.band_power(det, bur.carrier_hz, fs)
    before, after, S = 75, 120, P.max_shift
    L = before + after
    pk, _ = ps.burst_peaks(power, fs, P, before + S + 5, len(x) - after - S - 5)
    env = np.convolve(power, np.ones(6) / 6, "same")
    st = pk - before + ps._align(env, pk, np.arange(pk.size), before, after, S, P.align_rounds)
    yb = ss.sosfiltfilt(ss.butter(4, list(bur.carrier_hz), btype="bandpass", fs=fs, output="sos"), y, axis=0)
    W = np.arange(-3, 4)
    B = np.stack([yb[(st + w)[:, None] + np.arange(L)[None, :]] for w in W], 1)
    tpl = B[:, 3].mean(0)
    for _ in range(2):
        best = W[np.einsum("nslc,lc->ns", B, tpl).argmax(1)]
        tpl = B[np.arange(len(st)), best + 3].mean(0)
    noise = np.median(np.abs(y), 0) / 0.6745
    rows = [{"tetrode": f"shift {w:+d}", "bursts_share": float(np.mean(best == w))} for w in W]
    for name, s in (("envelope", st), ("refined", st + best)):
        Y = y[s[:, None] + np.arange(L)[None, :]]
        R = Y - Y.mean(0)
        for g in np.unique(groups):
            c = groups == g
            rows.append({"tetrode": f"TT{g + 1}", "alignment": name,
                         "template_ptp_sd": float(np.ptp(Y.mean(0)[:, c], 0).max() / noise[c].mean()),
                         "residual_rms_sd": float(np.sqrt((R[:, :, c] ** 2).mean()) / noise[c].mean())})
    df = pd.DataFrame(rows)
    df.insert(0, "block_start_s", (start + 3000) / fs)
    df.to_csv(a.out, index=False)
    print(f"{pk.size} bursts"); print(df.round(4).to_string(index=False))


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("experiment"); ap.add_argument("block", type=float); ap.add_argument("out")
    main(ap.parse_args())
