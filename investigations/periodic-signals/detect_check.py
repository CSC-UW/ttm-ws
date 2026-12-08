"""Burst detection on chosen 60 s blocks, on the raw store without the manifest's bad channels, with
the 7 to 8.6 kHz power summed over all channels (as clean.py), over the channels outside their
tetrode's bad periods (ttm.periodic_subtraction), and over the tetrodes without a bad period in the
block: peaks found, peaks the train filter keeps, and the share of kept intervals of one period.
~/projects/ttm-ws/.venv/bin/python detect_check.py EXPERIMENT OUT_CSV BLOCK_START_S [...]"""
import argparse

import numpy as np
import pandas as pd
from _session import session
from ttm import carry as cr
from ttm import periodic_subtraction as ps


def main(a):
    exp, raw, _, signals = session(a.experiment)
    bur = next(s for s in signals if s.carrier_hz is not None)
    fs = raw.get_sampling_frequency()
    P = ps.SubtractionParams()
    groups = np.asarray(raw.get_property("group")).astype(int)
    bad = cr.read_bad_periods(exp.bad_periods_dir / "bad_periods.csv", fs)
    period = fs / np.mean(bur.freq_hz)
    rows = []
    for t in a.blocks:
        start = int(t * fs) // 1_800_000 * 1_800_000 - 3000
        n = 1_806_000
        det = raw.get_traces(start_frame=start, end_frame=start + n).astype(np.float32)
        masks, good = ps._bad_masks(bad, groups, start, n)
        clean_tt = np.isin(groups, [g for g in np.unique(groups) if g not in masks])
        variants = {"all_channels": (None, None),
                    "outside_bad_periods": (good, None if good is None else ~good.any(1)),
                    "tetrodes_without_bad_periods": (np.repeat(clean_tt[None], n, 0), None)}
        for name, (gd, nod) in variants.items():
            power = ps.band_power(det, bur.carrier_hz, fs, P.filter_order, gd)
            pk, _ = ps.burst_peaks(power, fs, P, 85, n - 130, exclude=nod)
            prev, nxt = ps.train_neighbours(pk, fs, bur.freq_hz, P.train_tolerance_ms)
            kept = pk[prev | nxt]
            k = np.round(np.diff(kept) / period)
            rows.append({"block_start_s": (start + 3000) / fs, "variant": name,
                         "tetrodes_with_bad_periods": " ".join(f"TT{g + 1}" for g in sorted(masks)),
                         "found": pk.size, "kept": kept.size, "kept_one_period_share": float(np.mean(k == 1)),
                         "expected": round((n - 215) / period)})
        print(f"block at {(start + 3000) / fs:.0f} s done", flush=True)
    df = pd.DataFrame(rows)
    df.to_csv(a.out, index=False)
    print(df.round(4).to_string(index=False))


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("experiment"); ap.add_argument("out"); ap.add_argument("blocks", nargs="+", type=float)
    main(ap.parse_args())
