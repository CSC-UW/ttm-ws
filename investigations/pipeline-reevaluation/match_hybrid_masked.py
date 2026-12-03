"""The real-spike hybrid (hybrid_gated) matched by circus-omp with atoms under the selection threshold left out of the
peak search (omp_masked.py).

hybrid_gated/run.py (in the peel design folder, read only: wobble/design/real/hybrid_gated) matched each case and
condition with the pipeline's bounds and two selections, "locprod" (stock) and "gateprod" (select_within_bounds as
the pin has it). This adds "maskprod" (CircusOMPMasked, select_within_bounds=True) and "unbprod"
(CircusOMPUnblocked, select_within_bounds=False: stock's 0.25 applied before the peak search), and can redo
"locprod" and "gateprod" with the installed spikeinterface to check that they reproduce the stored output. It
matches the injected traces only ("hyb"), in 1 s chunks plus circus's margin, writing OUT_DIR/<key>__<cond>__<family>.npz
in run.py's format. admit_hybrid_gated.py --extra OUT_DIR admits them.

PYTHONPATH=packages/ttm/src:investigations/pipeline-reevaluation \\
  .venv/bin/python match_hybrid_masked.py OUT_DIR [--families maskprod unbprod] [--keys KEY ...] [--jobs 16]
"""
import argparse
import os
import sys
import time
import types

for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMBA_NUM_THREADS"):
    os.environ[v] = "1"
DESIGN = os.path.expanduser("~/projects/spikeinterface-circus-omp-notes/wobble/design/real")
STORED = f"{DESIGN}/hybrid_gated/out"
sys.path[:0] = [f"{DESIGN}/hybrid_snip", f"{DESIGN}/hybrid", DESIGN]

import numpy as np  # noqa: E402
from joblib import Parallel, delayed  # noqa: E402

FAMILIES = {"locprod": ("CircusOMPPeeler", False), "gateprod": ("CircusOMPPeeler", True),
            "unbprod": ("CircusOMPUnblocked", False), "maskprod": ("CircusOMPMasked", True)}


def job(key, cond, family, out_dir):
    import omp_masked
    import prep
    import prep_snip
    from spikeinterface.core import NumpyRecording, Templates
    from spikeinterface.sortingcomponents.matching import circus
    from ttm import carry as cr

    cls_name, within = FAMILIES[family]
    cls = getattr(circus if cls_name == "CircusOMPPeeler" else omp_masked, cls_name)
    d = prep_snip.load(key, cond)
    T, nbefore, fs = d["T"], int(d["nbefore"]), float(d["fs"])
    K, L, C = T.shape
    ch, m, n_chunks = prep.CHUNK, prep.M, prep.SECONDS
    sigma = cr.mf_noise(d["Y"][m : m + n_chunks * ch], T)
    amplitudes = cr.amplitude_bounds(types.SimpleNamespace(T=T), sigma, cr.CarryParams())
    rec = NumpyRecording([np.zeros((1000, C), np.float32)], sampling_frequency=fs)
    tpl = Templates(templates_array=T.astype(np.float32), sampling_frequency=fs, nbefore=nbefore, is_in_uV=False,
                    sparsity_mask=np.ones((K, C), bool), channel_ids=rec.channel_ids, unit_ids=np.arange(K), probe=None)
    node = cls(rec, tpl, amplitudes=amplitudes, select_within_bounds=within)
    try:
        margin = node.get_margin()
        res = dict(margin=margin, sigma=sigma, lower=np.asarray(amplitudes, np.float64).reshape(-1, 2)[:, 0].copy(),
                   norm=np.sqrt((T.astype(np.float64) ** 2).sum((1, 2))))
        node.compute_matching(d["Y"][m - margin : m + ch + margin].copy(), 0, 0, 0)
        S, U, A, secs = [], [], [], np.full(n_chunks, np.nan)
        for i in range(n_chunks):
            x = d["Y"][m + i * ch - margin : m + (i + 1) * ch + margin].copy()
            t0 = time.perf_counter()
            o = node.compute_matching(x, 0, 0, 0)
            secs[i] = time.perf_counter() - t0
            s = o["sample_index"].astype(np.int64)
            keep = (s >= margin) & (s < margin + ch)
            S.append(i * ch + s[keep] - margin)
            U.append(o["cluster_index"].astype(np.int64)[keep])
            A.append(o["amplitude"].astype(np.float64)[keep])
        res.update(hyb_t=np.concatenate(S), hyb_u=np.concatenate(U), hyb_a=np.concatenate(A), hyb_secs=secs)
    finally:
        node.clean()
    tag = f"{out_dir}/{key}__{cond}__{family}"
    np.savez(tag + ".tmp.npz", **res)
    os.replace(tag + ".tmp.npz", tag + ".npz")
    return f"{key} {cond} {family}: {len(res['hyb_t'])} fits in {np.nansum(secs):.0f} s"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("out_dir")
    ap.add_argument("--families", nargs="+", default=["maskprod", "unbprod"])
    ap.add_argument("--conds", nargs="+", default=["A", "B", "C"])
    ap.add_argument("--keys", nargs="+")
    ap.add_argument("--jobs", type=int, default=16)
    args = ap.parse_args()
    os.makedirs(args.out_dir, exist_ok=True)
    keys = args.keys or sorted(f.split("__")[0] for f in os.listdir(STORED) if f.endswith("__A__locprod.npz"))
    todo = [(k, c, f) for k in keys for c in args.conds for f in args.families
            if not os.path.exists(f"{args.out_dir}/{k}__{c}__{f}.npz")]
    for line in Parallel(n_jobs=args.jobs, return_as="generator_unordered")(
            delayed(job)(k, c, f, args.out_dir) for k, c, f in todo):
        print(line, flush=True)


if __name__ == "__main__":
    main()
