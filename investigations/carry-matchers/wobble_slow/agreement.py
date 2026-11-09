"""Agreement of harness.py's spike outputs with fixed wobble's, on the same chunk: per run, the share of
fixed's spikes with a spike of the same unit at the same sample, and within 3 samples, and the total counts;
for identical counts, whether every field matches.

Run: python agreement.py FIXED_GLOB OTHER_GLOB [OTHER_GLOB ...]   (globs of harness.py's spikes_*.npz)
"""
import glob
import sys

import numpy as np


def load(pattern):
    out = {}
    for f in sorted(glob.glob(pattern)):
        z = np.load(f)
        out.update({k: z[k] for k in z.files})
    return out


ref = load(sys.argv[1])
for pattern in sys.argv[2:]:
    other = load(pattern)
    n_ref = n_other = exact = near = identical = 0
    for k, a in ref.items():
        b = other.get(k)
        if b is None:
            continue
        n_ref, n_other = n_ref + a.size, n_other + b.size
        identical += a.size == b.size and all(np.array_equal(a[f], b[f]) for f in a.dtype.names)
        for u in np.unique(a["cluster_index"]):
            sa = np.sort(a["sample_index"][a["cluster_index"] == u])
            sb = np.sort(b["sample_index"][b["cluster_index"] == u])
            if sb.size == 0:
                continue
            j = np.clip(np.searchsorted(sb, sa), 1, max(sb.size - 1, 1))
            d = np.minimum(np.abs(sb[j] - sa), np.abs(sb[j - 1] - sa)) if sb.size > 1 else np.abs(sb[0] - sa)
            exact += int((d == 0).sum())
            near += int((d <= 3).sum())
    print(f"{pattern}: fixed {n_ref} spikes, other {n_other}; same sample and unit {exact / n_ref:.3f}, "
          f"same unit within 3 samples {near / n_ref:.3f}; tetrodes identical in every field: {identical} of {len(ref)}")
