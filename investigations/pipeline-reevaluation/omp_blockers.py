"""Where are the spikes that unblocked selection finds and stock circus-omp misses, relative to stock's blocking peaks?

On one dataset of select_within_bounds_generated.py (DATA_DIR/seedN, its first --seconds), circus-omp as released in
0.105.4 (omp_release.py) runs chunk by chunk (1 s plus its margin), stock and unblocked. In the stock run, when the
loop has ended, the "blockers" are the samples where the best template's scalar product is the largest within the
vicinity (circus-omp's maximum filter) but its amplitude estimate is not over 0.25, so it was never selected. Each
blocker is recorded with its template, product and estimate, and whether stock returned a fit of the same template
within one template length of it (a remainder of a fitted spike) or not.

Each ground-truth spike is labelled by the two runs' fits (same unit within 3 samples, one to one): found by both,
recovered (unblocked only), lost (stock only) or missed by both. For each label the script prints the share of
spikes that lie within the maximum filter's reach (vicinity // 2 samples) of a blocker whose product is at least the
spike's own (its template's norm times its size), and summarizes the blockers. For the recovered spikes and those
missed by both it then reads, from stock's products when its loop ended, why stock did not select the spike: its own
amplitude estimate there was not over 0.25; another template was best at its sample, or a larger product lay within
reach, whose estimate was not over 0.25 (unselectable); or only selectable products outranked it (left when the
loop stopped).

PYTHONPATH=packages/ttm/src:investigations/pipeline-reevaluation .venv/bin/python omp_blockers.py DATA_DIR/seed0 \\
    [--seconds 30] [--jobs 15]
"""
import argparse
import inspect
import pickle
import textwrap
from pathlib import Path

import numpy as np
from joblib import Parallel, delayed

ap = argparse.ArgumentParser()
ap.add_argument("folder", type=Path)
ap.add_argument("--seconds", type=int, default=30)
ap.add_argument("--jobs", type=int, default=15)
args = ap.parse_args()

FINAL = """        is_valid = (final_amplitudes > min_amplitude) * (final_amplitudes < max_amplitude)
        valid_indices = np.where(is_valid)
"""
RECORD = """        _best = np.argmax(scalar_products, axis=0)
        _prod = scalar_products[_best, np.arange(_best.size)]
        _peak = ndimage.maximum_filter(_prod, size=self.vicinity, mode="constant", cval=0)
        _blk = np.flatnonzero((np.abs(_prod - _peak) < 1e-9) & (_prod > 0) & (_prod / self.norms[_best] <= 0.25))
        self._blockers = (_blk, _best[_blk], _prod[_blk], _prod[_blk] / self.norms[_best[_blk]])
        self._final = (scalar_products, _best, _prod)
"""


def run_chunks(folder, chunks, gt_t, gt_u):
    import omp_release
    from spikeinterface.core import Templates, get_chunk_with_margin, load

    src = inspect.getsource(omp_release.release.CircusOMPPeeler.compute_matching)
    assert src.count(FINAL) == 1
    ns = {}
    exec(textwrap.dedent(src.replace(FINAL, RECORD + FINAL)), vars(omp_release.release), ns)  # noqa: S102
    Instrumented = type("Instrumented", (omp_release.CircusOMPRelease,), {"compute_matching": ns["compute_matching"]})
    d = pickle.load(open(folder / "gt.pkl", "rb"))
    templates = Templates.from_dict(d["templates"])
    rec = load(folder / "rec")
    fs = int(rec.sampling_frequency)
    nodes = {"stock": Instrumented(rec, templates), "unblocked": omp_release.CircusOMPReleaseUnblocked(rec, templates)}
    out = {k: [] for k in nodes}
    blockers, state = [], []
    seg = rec._recording_segments[0]
    reach = nodes["stock"].vicinity // 2
    for c in chunks:
        s0, s1 = c * fs, (c + 1) * fs
        for name, node in nodes.items():
            margin = node.get_margin()
            tr, _, _ = get_chunk_with_margin(seg, s0, s1, None, margin, add_zeros=True)
            sp = node.compute_matching(np.ascontiguousarray(tr, dtype=np.float32), s0, s1, 0)
            keep = (sp["sample_index"] >= margin) & (sp["sample_index"] < tr.shape[0] - margin)
            sp = sp[keep]
            out[name].append(np.c_[s0 - margin + sp["sample_index"].astype(np.int64), sp["cluster_index"]])
            if name == "stock":
                idx, best, prod, est = node._blockers
                t = s0 - margin + idx + node.nbefore
                ok = (t >= s0) & (t < s1)
                blockers.append(np.c_[t[ok], best[ok], prod[ok], est[ok]])
                sps, fbest, fprod = node._final
                nrm = node.norms.astype(np.float64)
                for j in np.flatnonzero((gt_t >= s0) & (gt_t < s1)):
                    q = gt_t[j] - (s0 - margin) - node.nbefore
                    lo, hi = max(q - reach, 0), min(q + reach + 1, fprod.size)
                    k = lo + int(np.argmax(fprod[lo:hi]))
                    state.append((j, sps[gt_u[j], q], sps[gt_u[j], q] / nrm[gt_u[j]], fbest[q] == gt_u[j],
                                  fprod[q] / nrm[fbest[q]], fprod[k], fprod[k] / nrm[fbest[k]]))
    vicinity, norms = nodes["stock"].vicinity, nodes["stock"].norms.astype(np.float64)
    for node in nodes.values():
        node.clean()
    return ({k: np.concatenate(v) for k, v in out.items()}, np.concatenate(blockers), vicinity, norms,
            np.array(state, dtype=np.float64).reshape(-1, 7))


def match(gt_t, gt_u, fits):
    hit = np.zeros(gt_t.size, bool)
    for u in np.unique(gt_u):
        g = np.flatnonzero(gt_u == u)
        f = np.sort(fits[fits[:, 1] == u, 0])
        used = np.zeros(f.size, bool)
        for j in g[np.argsort(gt_t[g])]:
            for q in range(np.searchsorted(f, gt_t[j] - 3), np.searchsorted(f, gt_t[j] + 3, side="right")):
                if not used[q]:
                    used[q] = hit[j] = True
                    break
    return hit


d = pickle.load(open(args.folder / "gt.pkl", "rb"))
sel = d["spikes"]["sample_index"] < args.seconds * int(d["fs"])
gt_t, gt_u = d["spikes"]["sample_index"][sel].astype(np.int64), d["spikes"]["unit_index"][sel].astype(np.int64)
groups = np.array_split(np.arange(args.seconds), args.jobs)
parts = Parallel(n_jobs=args.jobs)(delayed(run_chunks)(args.folder, g, gt_t, gt_u) for g in groups if g.size)
fits = {k: np.concatenate([p[0][k] for p in parts]) for k in ("stock", "unblocked")}
blk = np.concatenate([p[1] for p in parts])
vicinity, norms = parts[0][2], parts[0][3]
st = np.concatenate([p[4] for p in parts])
st = st[np.argsort(st[:, 0])]
assert np.array_equal(st[:, 0].astype(np.int64), np.arange(gt_t.size))
own_now, est_now, is_best, best_est, max_prod, max_est = st[:, 1:].T
size = d["factor"][sel]
hs, hu = match(gt_t, gt_u, fits["stock"]), match(gt_t, gt_u, fits["unblocked"])
labels = {"found by both": hs & hu, "recovered (unblocked only)": ~hs & hu, "lost (stock only)": hs & ~hu,
          "missed by both": ~hs & ~hu}

bt, bu, bp, be = blk[:, 0].astype(np.int64), blk[:, 1].astype(np.int64), blk[:, 2], blk[:, 3]
order = np.argsort(bt)
bt, bu, bp, be = bt[order], bu[order], bp[order], be[order]
reach = vicinity // 2
own = norms[gt_u] * size
covered = np.zeros(gt_t.size, bool)
for j in range(gt_t.size):
    a, b = np.searchsorted(bt, gt_t[j] - reach), np.searchsorted(bt, gt_t[j] + reach, side="right")
    covered[j] = bool(np.any(bp[a:b] >= own[j]))
print(f"{args.seconds} s, {gt_t.size} ground-truth spikes, vicinity {vicinity} samples, {bt.size} blockers "
      f"({bt.size / args.seconds:.0f} per s)")
for name, m in labels.items():
    print(f"  {name}: {m.sum()} spikes, {covered[m].mean():.3f} within {reach} samples of a blocker with a product at "
          f"least their own")
sf = fits["stock"]
remainder = np.zeros(bt.size, bool)
for k in range(bt.size):
    f = sf[sf[:, 1] == bu[k], 0]
    remainder[k] = f.size > 0 and np.min(np.abs(f - bt[k])) <= 90
q = np.quantile(norms, [0.5, 0.9])
print(f"  blockers: estimate median {np.median(be):.3f}; product median {np.median(bp):.1f} (template norms: median "
      f"{q[0]:.1f}, 90th percentile {q[1]:.1f}); their templates' norm median {np.median(norms[bu]):.1f}; "
      f"{remainder.mean():.3f} within 90 samples of a stock fit of the same template")
rec_m = labels["recovered (unblocked only)"]
if rec_m.any():
    print(f"  recovered spikes: own product median {np.median(own[rec_m]):.1f}; units' template norm median "
          f"{np.median(norms[gt_u[rec_m]]):.1f}; share from templates with snr >= 5 {np.mean(d['snr'][gt_u[rec_m]] >= 5):.3f}")

# Why stock did not select each recovered spike, read from the products when its loop ended: its own amplitude
# estimate there not over 0.25; another template best at its sample, or a larger product within reach, whose estimate
# is not over 0.25 (unselectable) or is (selectable, left when the loop stopped); or none of these.
m = rec_m
low = est_now <= 0.25
other = ~low & ((is_best == 0) | (max_prod > own_now + 1e-6))
unsel = other & (((is_best == 0) & (best_est <= 0.25)) | ((max_prod > own_now + 1e-6) & (max_est <= 0.25)))
cats = {"own estimate not over 0.25 at the end": low, "outranked by an unselectable product": unsel,
        "outranked only by selectable products": other & ~unsel, "none of these": ~low & ~other}
print("  recovered spikes, by why stock left them:")
for name, c in cats.items():
    print(f"    {name}: {np.sum(m & c)} ({np.mean(c[m]):.3f})")
print("  missed by both, the same:")
mb = labels["missed by both"]
for name, c in cats.items():
    print(f"    {name}: {np.sum(mb & c)} ({np.mean(c[mb]):.3f})")
