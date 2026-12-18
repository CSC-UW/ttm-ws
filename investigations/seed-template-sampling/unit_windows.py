"""Spikes of some units of two runs in blocks of carry windows, and the share of each of run B's units' spikes in
the block that are within ../pipeline-reevaluation/native_48h.py's tolerance of a spike of each of run A's units
(its lag over the whole session) or of none of them. args: run_a run_b units_a units_b windows_per_block"""
import sys, pathlib, numpy as np, spikeinterface as si
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1] / "pipeline-reevaluation"))
import native_48h as nv  # noqa: E402
ra, rb = map(pathlib.Path, sys.argv[1:3])
ua, ub = ([int(u) for u in a.split(",")] for a in sys.argv[3:5])
per = int(sys.argv[5])
A, B = (si.load(r / "sorting_mua") for r in (ra, rb))
TA = {u: np.sort(A.get_unit_spike_train(u)).astype(np.int64) for u in ua}
TB = {u: np.sort(B.get_unit_spike_train(u)).astype(np.int64) for u in ub}
hits = {(v, u): nv.lag_share(TB[v], TA[u])[1] for v in ub for u in ua}
blk = int(per * 1800 * 30000)
n = max(t.max() for t in [*TA.values(), *TB.values()] if t.size) // blk + 1
print(f"windows per block {per}; {ra.name} units {ua}, {rb.name} units {ub}")
for k in range(n):
    a, b = k * blk, (k + 1) * blk
    cnt = " ".join(f"{ra.name} {u} {np.sum((t >= a) & (t < b))}" for u, t in TA.items())
    cnt += " | " + " ".join(f"{rb.name} {u} {np.sum((t >= a) & (t < b))}" for u, t in TB.items())
    print(f"w{k * per}-{(k + 1) * per - 1}: {cnt}")
    for v in ub:
        m = (TB[v] >= a) & (TB[v] < b)
        if m.sum():
            anyh = np.zeros(m.sum(), bool)
            parts = []
            for u in ua:
                h = hits[v, u][m]; anyh |= h; parts.append(f"{u} {h.mean():.2f}")
            print(f"   {rb.name} {v} in {ra.name}: " + ", ".join(parts) + f", none {1 - anyh.mean():.2f}")
