"""Per tetrode: units of bank A matched to bank B by shift-cosine (greedy, best first), cosine of each match,
and units only in one. args: label a.npz b.npz"""
import sys, numpy as np
from ttm import carry as cr
from ttm.tracking import cosine_from_templates
label, A, B = sys.argv[1], cr.Bank.load(sys.argv[2]), cr.Bank.load(sys.argv[3])
rows, onlyA, onlyB, cos_all = [], [], [], []
for g in sorted(set(A.group) | set(B.group)):
    ia, ib = np.flatnonzero(A.group == g), np.flatnonzero(B.group == g)
    C = np.array([[cosine_from_templates(A.T[i], B.T[j], max_shift_samples=10) for j in ib] for i in ia]).reshape(len(ia), len(ib))
    used_a, used_b, pairs = set(), set(), []
    for k in np.argsort(-C, axis=None):
        i, j = divmod(int(k), len(ib))
        if i in used_a or j in used_b or C[i, j] < 0.9:
            continue
        used_a.add(i); used_b.add(j); pairs.append(C[i, j])
    cos_all += pairs
    la = [int(A.ids[ia[i]]) for i in range(len(ia)) if i not in used_a]
    lb = [int(B.ids[ib[j]]) for j in range(len(ib)) if j not in used_b]
    if la or lb or (pairs and min(pairs) < 0.99):
        rows.append(f"  TT{g+1}: {len(ia)} -> {len(ib)}, matched {len(pairs)} (min cos {min(pairs) if pairs else np.nan:.3f}), only in A {la}, only in B {lb}")
    onlyA += la; onlyB += lb
c = np.array(cos_all)
print(f"{label}: A {len(A.ids)} units, B {len(B.ids)}; matched {c.size} (cosine median {np.median(c):.4f}, min {c.min():.3f}, "
      f"max {c.max():.4f}); only in A {len(onlyA)}, only in B {len(onlyB)}")
print("\n".join(rows))
