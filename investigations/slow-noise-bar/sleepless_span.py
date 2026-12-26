"""What leaving sleep out of the noise trace does to the slow level the tetrodes share.

    sleepless_span.py TRACE_PREFIX SESSION BAD_PERIODS.csv HYPNOGRAM.csv OUT.csv

TRACE_PREFIX is the folder and stem of rand-rem-ws's ttm-noise-timescales/results/noise_seed: the noise of
the seed templates on 2 s every 10 s (noise_seed_SESSION.parquet) and per window
(noise_seed_window_SESSION.parquet). For the recording as scored, and with every piece outside scored
wake left out of a span of hours, one row with the range over the windows of the level the tetrodes
share (ttm.slow_noise.shared_range, natural log) and the largest rise of a window's factor over the
recording as scored (the median over tetrodes, natural log). The deprivation, hours 24 to 29, has little
or no sleep of its own, so a span that ends at hour 24 leaves about 11 h or more without any.
"""
import sys

import numpy as np
import pandas as pd
from ttm import carry as cr
from ttm import slow_noise as sn

FS = 30000.0
SPANS = [(6, 12), (10, 16), (32, 38), (34, 40), (30, 36), (6, 16), (6, 18), (32, 44), (18, 24), (12, 24), (0, 12), (36, 48),
         (0, 48)]


def load(prefix, session):
    d = pd.read_parquet(f"{prefix}_{session}.parquet")
    w = pd.read_parquet(f"{prefix}_window_{session}.parquet")
    d["frame"] = np.round(d.t * FS).astype(np.int64)
    p = d.pivot_table(index="frame", columns="unit", values="sigma")
    return {"ids": p.columns.to_numpy(), "group": d.groupby("unit").group.first()[p.columns].to_numpy(),
            "frames": p.index.to_numpy(), "sigma": p.to_numpy(),
            "sigma_window": w.pivot_table(index="window", columns="unit", values="sigma_window")[p.columns].to_numpy()}


def log_factor(table):
    return np.log(table.pivot(index="window", columns="group", values="scale"))


def main(prefix, session, bad_csv, hypnogram, out):
    trace, bad = load(prefix, session), cr.read_bad_periods(bad_csv, FS)
    h = pd.read_csv(hypnogram).sort_values("start_s")
    t = trace["frames"] / FS
    j = np.searchsorted(h.start_s.to_numpy(), t, side="right") - 1
    wake = (j >= 0) & (t < h.end_s.to_numpy()[np.maximum(j, 0)]) & (h.label.to_numpy()[np.maximum(j, 0)] == "Wake")
    groups = np.unique(trace["group"])
    ref = sn.noise_scale_table(trace, groups, fs=FS, bad_periods=bad)
    rows = [{"session": session, "span_h": "none", "shared_range": sn.shared_range(ref), "largest_rise": 0.0}]
    for lo, hi in SPANS:
        keep = wake | (t < lo * 3600) | (t >= hi * 3600)
        tab = sn.noise_scale_table({**trace, "frames": trace["frames"][keep], "sigma": trace["sigma"][keep]}, groups,
                                   fs=FS, bad_periods=bad)
        rows.append({"session": session, "span_h": f"{lo}-{hi}", "shared_range": sn.shared_range(tab),
                     "largest_rise": (log_factor(tab) - log_factor(ref)).median(axis=1).max()})
    df = pd.DataFrame(rows).assign(warns=lambda r: r.shared_range > sn.SlowNoiseParams().shared_range_warn)
    df.round(3).to_csv(out, index=False)
    print(df.round(3).to_string(index=False))


if __name__ == "__main__":
    main(*sys.argv[1:])
