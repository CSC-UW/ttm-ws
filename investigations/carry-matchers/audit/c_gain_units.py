"""For close different-unit pairs (|lag| <= 3 frames, same tetrode) in Track G's raw wobble output at window 55:
would the second spike pass wobble's threshold under the fixed objective? Each member is placed at its best
sub-sample shift (1/8 sample, +-1 sample, as wobble's jitter 8). The member with the larger unit-amplitude
objective 2<x,t> - |t|^2 is taken as found first. For the second:
  stock  = 2<x - t1, t2> - |t2|^2          (first taken out at unit amplitude, the stock detection objective)
  fixed  = |x - a1 t1|^2 - min_a |x - a t1 - t2|^2   (gain of adding t2 at unit amplitude with t1 refitted)
  free   = |x - a1 t1|^2 - min_{a,b} |x - a t1 - b t2|^2
and the threshold (0.35 x the bank's median template energy). Read-only on /nvme.

usage: c_gain.py arm window max_pairs [gated]"""
import sys

import numpy as np

P = "/nvme/neuropixels/tetrode_data/2026-05-27_09-07-52/sortings_seed42_pcafix/track_eval"
BIN = f"{P}/mp_long_s2000_d170000/binary/traces_cached_seg0.raw"
WLEN = 1800 * 30000
NB, NS = 30, 90
arm, wi, MAXP = sys.argv[1], int(sys.argv[2]), int(sys.argv[3])
MAXLAG = int(sys.argv[5]) if len(sys.argv) > 5 else 3
gated = len(sys.argv) > 4 and sys.argv[4] == "gated"
rng = np.random.default_rng(1)
nfr = np.memmap(BIN, dtype="<f4", mode="r").size // 64
X = np.memmap(BIN, dtype="<f4", mode="r", shape=(nfr, 64))
rec_groups = np.load(f"{P}/mp_long_s2000_d170000/binary/properties/group.npy").astype(int)
z = np.load(f"{P}/wobble_span/span_{arm}/raw/w{wi}.npz")
s, ci, r = z["sample_index"], z["cluster_index"], z["r"]
if gated:
    k = r >= 0.6
    s, ci, r = s[k], ci[k], r[k]
groups = z["groups"].astype(int)
T4 = z["templates4"].astype(np.float64)
thr = float(z["threshold"])
SH = np.arange(-8, 9) / 8.0  # shifts in samples


def shifted(t, d):
    """Template t (NS x 4) delayed by d samples (fractional), by linear interpolation; zero outside."""
    n = np.arange(NS)
    out = np.empty_like(t)
    for c in range(t.shape[1]):
        out[:, c] = np.interp(n - d, n, t[:, c], left=0.0, right=0.0)
    return out


# close pairs, each once
pairs = []
for g in np.unique(groups[ci]):
    on = np.flatnonzero(groups[ci] == g)
    o = on[np.argsort(s[on], kind="stable")]
    ss, uu = s[o], ci[o]
    for k in range(1, 12):
        i = np.arange(ss.size - k)
        j = i + k
        ok = (uu[i] != uu[j]) & (ss[j] - ss[i] <= MAXLAG)
        pairs += list(zip(o[i[ok]], o[j[ok]]))
pairs = np.array(sorted(set(pairs)))
n_pairs = len(pairs)
pairs = pairs[(s[pairs[:, 0]] > 60) & (s[pairs[:, 1]] < WLEN - 120)]
if len(pairs) > MAXP:
    pairs = pairs[rng.choice(len(pairs), MAXP, replace=False)]
a0 = wi * WLEN
rows = []
for i, j in pairs:
    ch = np.flatnonzero(rec_groups == groups[ci[i]])
    lo = min(s[i], s[j]) - NB - 2
    hi = max(s[i], s[j]) - NB + NS + 2
    x = np.asarray(X[a0 + lo : a0 + hi][:, ch], dtype=np.float64).ravel()

    def placed(k, d):
        c = np.zeros((hi - lo, len(ch)))
        st = s[k] - NB - lo
        c[st : st + NS] = shifted(T4[ci[k]], d)
        return c.ravel()

    best = {}
    for k in (i, j):
        cand = [placed(k, d) for d in SH]
        obj = [2 * x @ c - c @ c for c in cand]
        m = int(np.argmax(obj))
        best[k] = (obj[m], cand)
    first, second = (i, j) if best[i][0] >= best[j][0] else (j, i)
    o1, cands1 = best[first]
    t1 = cands1[int(np.argmax([2 * x @ c - c @ c for c in cands1]))]
    a1 = (x @ t1) / (t1 @ t1)
    r1 = x - a1 * t1
    e1 = r1 @ r1
    stock, fixed, free = -np.inf, -np.inf, -np.inf
    for t2 in best[second][1]:
        stock = max(stock, 2 * (x - t1) @ t2 - t2 @ t2)
        y = x - t2
        a = (y @ t1) / (t1 @ t1)
        fixed = max(fixed, e1 - np.sum((y - a * t1) ** 2))
        A = np.stack([t1, t2], 1)
        coef = np.linalg.lstsq(A, x, rcond=None)[0]
        free = max(free, e1 - np.sum((x - A @ coef) ** 2))
    rows.append((o1, stock, fixed, free, r[second], r[first], ci[second], ci[first]))
rows = np.array(rows)
o1, stock, fixed, free, r2, r1_, u2, u1 = rows.T
print(f"{arm} w{wi} lag<={MAXLAG} {'gated' if gated else 'ungated'}: {n_pairs:,d} close pairs, {len(rows)} refit; threshold {thr:.3g}")
print(f"  first spike's objective / threshold, median {np.median(o1 / thr):.2f}")
print(f"  second spike: stock objective > threshold in {100 * (stock > thr).mean():.1f} % (median ratio {np.median(stock / thr):.2f})")
print(f"  second spike: fixed (unit amplitude, first refitted) > threshold in {100 * (fixed > thr).mean():.1f} % "
      f"(median ratio {np.median(fixed / thr):.2f})")
print(f"  second spike: free-amplitude gain > threshold in {100 * (free > thr).mean():.1f} %")
print(f"  of pairs whose second spike fails the fixed criterion: second's cosine r>=0.6 in "
      f"{100 * (r2[fixed <= thr] >= 0.6).mean():.1f} %")
print(f"  estimated pairs the fix would not form: {(fixed <= thr).mean() * n_pairs:,.0f} of {n_pairs:,d} "
      f"({1000 * (fixed <= thr).mean() * n_pairs / s.size:.1f} per 1000 spikes of {s.size:,d})")
np.save(f"c_gainU_{arm}_w{wi}_lag{MAXLAG}{'_gated' if gated else ''}.npy", rows)
