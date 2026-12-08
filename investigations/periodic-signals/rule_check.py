"""ttm.periodic_subtraction's counts on chosen blocks with its current parameters, next to the counts
a finished binary stage wrote to periodic_subtraction.csv for the same blocks.
~/projects/ttm-ws/.venv/bin/python rule_check.py EXPERIMENT RUN BLOCK_START_S [...]"""
import argparse

import numpy as np
import pandas as pd
from _session import session
from ttm import carry as cr
from ttm import periodic_subtraction as ps


def main(a):
    exp, raw, pp, signals = session(a.experiment)
    fs = pp.get_sampling_frequency()
    P = ps.SubtractionParams()
    sigs = [s for s in signals if s.subtractable]
    bad = cr.read_bad_periods(exp.bad_periods_dir / "bad_periods.csv", fs)
    old = pd.read_csv(exp.sorting_dir(a.run, subdir="sortings_carry") / ps.STATS_FILENAME).set_index("start_frame")
    block = ps.block_frames(sigs, fs, P)
    m = round(P.margin_s * fs)
    groups = np.asarray(pp.get_property("group")).astype(int)
    for t in a.blocks:
        b0 = int(t * fs) // block * block
        lo, hi = max(0, b0 - m), b0 + block + m
        _, st = ps.subtract_block(pp.get_traces(start_frame=lo, end_frame=hi), raw.get_traces(start_frame=lo, end_frame=hi),
                                  lo, groups, sigs, fs, P, bad, np.asarray(raw.get_property("group")).astype(int),
                                  (b0 - lo, b0 - lo + block))
        now = {f"{k}_{q}": v for k, d in st.items() for q, v in d.items()}
        print(f"block at {b0 / fs:.0f} s, {a.run}:", {k: old.loc[b0, k] for k in now if k in old.columns})
        print(f"block at {b0 / fs:.0f} s, now:", now)


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("experiment"); ap.add_argument("run"); ap.add_argument("blocks", nargs="+", type=float)
    main(ap.parse_args())
