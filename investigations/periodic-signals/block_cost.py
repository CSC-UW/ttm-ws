"""Time and memory of one 60 s block of ttm-sort's binary stage with the periodic subtraction: the
preprocessing of the block with its margins, the read of the raw store, the subtraction, the peak
resident memory, and the same 60 s of preprocessing in the stage's 1 s chunks.
OMP_NUM_THREADS=1 ~/projects/ttm-ws/.venv/bin/python block_cost.py EXPERIMENT BLOCK_START_S"""
import argparse
import resource
import time

import numpy as np
from _session import session
from ttm import carry as cr
from ttm import periodic_subtraction as ps


def main(a):
    exp, raw, pp, signals = session(a.experiment)
    fs = pp.get_sampling_frequency()
    P = ps.SubtractionParams()
    block = ps.block_frames(signals, fs, P)
    b0 = int(a.block * fs) // block * block
    m = int(P.margin_s * fs)
    t = time.time(); x = pp.get_traces(start_frame=b0 - m, end_frame=b0 + block + m); t_pp = time.time() - t
    t = time.time(); det = raw.get_traces(start_frame=b0 - m, end_frame=b0 + block + m); t_det = time.time() - t
    bad = cr.read_bad_periods(exp.bad_periods_dir / "bad_periods.csv", fs)
    t = time.time()
    ps.subtract_block(x, det, b0 - m, np.asarray(pp.get_property("group")).astype(int),
                      [s for s in signals if s.subtractable], fs, P, bad)
    t_sub = time.time() - t
    rss = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1e6
    t = time.time()
    for c in range(b0, b0 + block, int(fs)):
        pp.get_traces(start_frame=c, end_frame=c + int(fs))
    t_chunks = time.time() - t
    print(f"block at {b0 / fs:.0f} s: preprocessing {t_pp:.1f} s, store read {t_det:.1f} s, subtraction "
          f"{t_sub:.1f} s, peak resident {rss:.1f} GB; the same 60 s in 1 s chunks {t_chunks:.1f} s")


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("experiment"); ap.add_argument("block", type=float)
    main(ap.parse_args())
