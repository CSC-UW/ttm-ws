"""time_event.py's wobble-scaled timing (16 jobs, 1 s chunks, per tetrode) on the 20 s outside and inside stretches,
for the spikeinterface tree on PYTHONPATH; saves the spikes. Run: PYTHONPATH=<tree>/src python pipeline_time.py LABEL OUT"""
import pathlib
import sys
import time

import numpy as np

sys.path.insert(0, "/Users/gfindlay@ad.wisc.edu/projects/ttm-ws/investigations/carry-matchers")
import run_matchers as rm  # noqa: E402

bk = rm.bk
label, out = sys.argv[1], pathlib.Path(sys.argv[2])
out.mkdir(parents=True, exist_ok=True)
rec = bk.open_recording(rm.ARMS["A_omp_stock"][0])
groups = np.asarray(rec.get_property("group")).astype(int)
bank = bk.whiten_bank(bk.Bank.load(bk.BAKE / "bank_start.npz"), bk.whitening_matrix(True), groups)
rm._EXTRA["wobble"] = rm.wobble_kwargs(0)
res = {}
for name, s0 in (("outside", 1900), ("inside", 2400)):
    win = rec.frame_slice(int(s0 * bk.FS), int((s0 + 20) * bk.FS))
    t0 = time.time()
    sp = rm.match(win, bank.templates(rec), per_tetrode=True, amplitudes=None, n_jobs=16, method="wobble-scaled")
    dt = time.time() - t0
    print(f"{label:8s} {name:8s} {sp.size:>9,d} spikes {dt:7.1f} s", flush=True)
    res[name] = sp
np.savez(out / f"pipeline_{label}.npz", **res)
