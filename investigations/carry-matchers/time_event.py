"""Matching time of wobble (threshold 0) and circus-omp per tetrode on 20 s inside the multi-tetrode
event of window 1 (2287 to 2696 s) and on 20 s outside it, with the starting bank whitened, in the
spikeinterface tree on the path. The server was shared, so only the ratio of the two stretches means
much.

Run: PYTHONPATH=<tree>/src .venv/bin/python investigations/carry-matchers/time_event.py
"""

from __future__ import annotations

import pathlib
import sys
import time

import numpy as np

HERE = pathlib.Path(__file__).parent
sys.path.insert(0, str(HERE))
import run_matchers as rm  # noqa: E402

bk = rm.bk
STRETCHES = {"outside (1900-1920 s)": 1900, "inside (2400-2420 s)": 2400}


def main():
    info = rm.tree_info()
    print(f"{info['head']} dirty={info['dirty']} wobble_fixed={info['wobble_fixed']}")
    arm = rm.ARMS["A_omp_stock"][0]
    rec = bk.open_recording(arm)
    groups = np.asarray(rec.get_property("group")).astype(int)
    bank = bk.whiten_bank(bk.Bank.load(bk.BAKE / "bank_start.npz"), bk.whitening_matrix(True), groups)
    rm._EXTRA["wobble"] = rm.wobble_kwargs(0)
    for label, s0 in STRETCHES.items():
        win = rec.frame_slice(int(s0 * bk.FS), int((s0 + 20) * bk.FS))
        for method in ("wobble-scaled", "circus-omp"):
            amps = None if method != "circus-omp" else bk.amplitude_bounds(bank, np.ones(len(bank.ids)), arm)
            t0 = time.time()
            sp = rm.match(win, bank.templates(rec), per_tetrode=True, amplitudes=amps, n_jobs=16, method=method)
            print(f"{label:22s} {method:14s} {sp.size:>9,d} spikes {time.time() - t0:7.1f} s", flush=True)


if __name__ == "__main__":
    main()
