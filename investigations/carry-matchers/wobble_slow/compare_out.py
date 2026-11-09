import glob, sys
import numpy as np
def load(p):
    out = {}
    for f in glob.glob(p):
        z = np.load(f)
        out.update({k: z[k] for k in z.files})
    return out
A, B = load(sys.argv[1]), load(sys.argv[2])
tot = same_all = 0
for k in sorted(A, key=lambda s: (int(s.split('_g')[0][1:]), int(s.split('_g')[1]))):
    a, b = A[k], B.get(k)
    if b is None: continue
    tot += len(a)
    if len(a) == len(b):
        si = np.array_equal(a['sample_index'], b['sample_index']); ci = np.array_equal(a['cluster_index'], b['cluster_index'])
        damp = np.max(np.abs(a['amplitude'] - b['amplitude']) / np.maximum(np.abs(a['amplitude']), 1e-9)) if len(a) else 0
        print(f"{k:8s} n={len(a):5d} same_times={si} same_units={ci} max_rel_amp_diff={damp:.2e}")
        same_all += si and ci
    else:
        sa = set(zip(a['sample_index'].tolist(), a['cluster_index'].tolist())); sb = set(zip(b['sample_index'].tolist(), b['cluster_index'].tolist()))
        print(f"{k:8s} n_a={len(a)} n_b={len(b)} shared={len(sa & sb)} only_a={len(sa - sb)} only_b={len(sb - sa)}")
print('total spikes a', tot)
