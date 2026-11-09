"""Time wobble-scaled (threshold 0, run_matchers settings) per tetrode and per function on 1 s chunks of the
whitened hybrid, single process, in the spikeinterface tree on PYTHONPATH.

Run: PYTHONPATH=<tree>/src python harness.py LABEL START_S N_CHUNKS OUT_DIR [tetrodes comma list]
"""

import collections
import json
import pathlib
import sys
import time

import numpy as np

WS = pathlib.Path("/Users/gfindlay@ad.wisc.edu/projects/ttm-ws")
sys.path.insert(0, str(WS / "investigations/carry-matchers"))
import run_matchers as rm  # noqa: E402

bk = rm.bk
from spikeinterface.core import get_chunk_with_margin  # noqa: E402
from spikeinterface.sortingcomponents.matching import wobble as wb  # noqa: E402

FIXED = hasattr(wb, "_JointFit")
T = collections.defaultdict(float)
N = collections.defaultdict(int)


def timed(name, fn):
    def wrapper(*a, **k):
        t0 = time.perf_counter()
        try:
            return fn(*a, **k)
        finally:
            T[name] += time.perf_counter() - t0
            N[name] += 1
    return wrapper


def instrument():
    wb.compute_objective = timed("compute_objective", wb.compute_objective)
    for name in ("find_peaks", "subtract_spike_train", "enforce_refractory"):
        f = getattr(wb.WobbleMatch, name).__func__
        setattr(wb.WobbleMatch, name, classmethod(timed(name, f)))
    if FIXED:
        from spikeinterface.sortingcomponents.matching import _wobble_numba as wn
        for name in ("add_spikes", "sync_objectives", "credit_projections"):
            setattr(wn, name, timed(name, getattr(wn, name)))
        init = wb._JointFit.__init__
        wb._JointFit.__init__ = timed("jointfit_init", init)


def main():
    label, s0, nchunks, out = sys.argv[1], float(sys.argv[2]), int(sys.argv[3]), pathlib.Path(sys.argv[4])
    only = [int(x) for x in sys.argv[5].split(",")] if len(sys.argv) > 5 else None
    out.mkdir(parents=True, exist_ok=True)
    rec = bk.open_recording(rm.ARMS["A_omp_stock"][0])
    groups = np.asarray(rec.get_property("group")).astype(int)
    bank = bk.whiten_bank(bk.Bank.load(bk.BAKE / "bank_start.npz"), bk.whitening_matrix(True), groups)
    node = bk.PerGroupMatchingArrays(rec, bank.templates(rec), method="wobble-scaled", amplitudes=None,
                                     **rm.wobble_kwargs(float(__import__("os").environ.get("WOBBLE_THRESHOLD", 0))))
    margin = node.get_margin()
    seg = rec._recording_segments[0]
    fs = int(bk.FS)
    # warm-up (numba compile or cache load), untimed: a short outside stretch
    tr, _, _ = get_chunk_with_margin(seg, 1900 * fs, 1900 * fs + 3000, None, margin, add_zeros=True)
    tr = np.asarray(tr, dtype=np.float32)
    for channels, units, part in node.parts:
        part.compute_matching(np.ascontiguousarray(tr[:, channels]), 0, 0, 0)
    instrument()
    import os
    if FIXED and os.environ.get("WOBBLE_MAXREP"):
        wb._JointFit.max_replacements = int(os.environ["WOBBLE_MAXREP"])
        print("max_replacements", wb._JointFit.max_replacements, flush=True)
    rows = []
    spikes_out = {}
    for c in range(nchunks):
        a = int((s0 + c) * fs)
        tr, _, _ = get_chunk_with_margin(seg, a, a + fs, None, margin, add_zeros=True)
        tr = np.asarray(tr, dtype=np.float32)
        for g, (channels, units, part) in enumerate(node.parts):
            if only is not None and g not in only:
                continue
            T.clear()
            N.clear()
            wn = sys.modules.get("spikeinterface.sortingcomponents.matching._wobble_numba")
            counting = wn is not None and hasattr(wn, "COUNTERS")
            if counting:
                wn.COUNTERS[:] = 0
                wn.RECORDS[:] = 0
            t0 = time.perf_counter()
            s = part.compute_matching(np.ascontiguousarray(tr[:, channels]), 0, 0, 0)
            wall = time.perf_counter() - t0
            inner = s[(s["sample_index"] >= margin) & (s["sample_index"] < tr.shape[0] - margin)]
            row = dict(label=label, chunk_s=s0 + c, tetrode=g, n_templates=len(units), spikes=int(len(s)),
                       spikes_inner=int(len(inner)), wall=wall, iterations=N["find_peaks"])
            row.update({f"t_{k}": v for k, v in T.items()})
            if counting:
                c_ = wn.COUNTERS
                n_ = int(c_[0])
                r_ = wn.RECORDS[: min(n_, len(wn.RECORDS))]
                row.update(detected=n_, places=int(c_[1]), sum_k=int(c_[2]), sum_k2=int(c_[3]), sum_k3=int(c_[4]),
                           max_k=int(c_[9]), zero_near=int(c_[10]), solves=int(c_[11]), resolves=int(c_[12]), resolve_size=int(c_[13]),
                           k0_mean=float(r_[:, 0].mean()) if n_ else 0.0,
                           pops_mean=float(r_[:, 1].mean()) if n_ else 0.0,
                           pops_p50=float(np.median(r_[:, 1])) if n_ else 0.0,
                           pops_max=int(r_[:, 1].max()) if n_ else 0,
                           moves_mean=float(r_[:, 2].mean()) if n_ else 0.0,
                           exhausted=int(r_[:, 3].sum()), zero0_mean=float(r_[:, 4].mean()) if n_ else 0.0)
                np.save(out / f"records_{label}_{s0 + c:g}_g{g}.npy", r_)
            rows.append(row)
            spikes_out[f"c{c}_g{g}"] = s
            print(json.dumps(row), flush=True)
    node.clean()
    np.savez(out / f"spikes_{label}_{s0:g}.npz", **spikes_out)
    (out / f"rows_{label}_{s0:g}.json").write_text(json.dumps(rows, indent=1))


if __name__ == "__main__":
    main()
