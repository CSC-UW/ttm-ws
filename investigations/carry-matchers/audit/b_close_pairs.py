"""Close different-unit pairs on one tetrode in the Track G stage-1 raw matcher output, and a joint least-squares
refit of each close pair on June's binary: does one member explain nothing once the other is fitted with it
(a re-detected remainder)? Window 55, where every arm starts from the same bank. Read-only on /nvme.

usage: b_close_pairs.py [window] [max_pairs]"""
import sys

import numpy as np

P = "/nvme/neuropixels/tetrode_data/2026-05-27_09-07-52/sortings_seed42_pcafix/track_eval"
BIN = f"{P}/mp_long_s2000_d170000/binary/traces_cached_seg0.raw"
WLEN = 1800 * 30000
NB, NS = 30, 90
wi = int(sys.argv[1]) if len(sys.argv) > 1 else 55
MAXP = int(sys.argv[2]) if len(sys.argv) > 2 else 3000
rng = np.random.default_rng(0)

nfr = np.memmap(BIN, dtype="<f4", mode="r").size // 64
X = np.memmap(BIN, dtype="<f4", mode="r", shape=(nfr, 64))


def load(arm):
    z = np.load(f"{P}/wobble_span/span_{arm}/raw/w{wi}.npz")
    return {k: z[k] for k in z.files}


def tetrode_channels(groups_rec):
    return {g: np.flatnonzero(groups_rec == g) for g in np.unique(groups_rec)}


import json
props = f"{P}/mp_long_s2000_d170000/binary/properties/group.npy"
rec_groups = np.load(props).astype(int)
chans = tetrode_channels(rec_groups)


def nearest_other(s, ci, g_of_unit):
    """Per spike: signed lag (frames) to the nearest spike of a different unit on the same tetrode, and its index."""
    tet = g_of_unit[ci]
    lag = np.full(s.size, 10**9, np.int64)
    idx = np.full(s.size, -1, np.int64)
    for g in np.unique(tet):
        on = np.flatnonzero(tet == g)
        o = on[np.argsort(s[on], kind="stable")]
        ss, uu = s[o], ci[o]
        n = ss.size
        for k in range(1, 40):
            for sign in (1, -1):
                j = np.arange(n) + sign * k
                ok = (j >= 0) & (j < n)
                i0 = np.flatnonzero(ok)
                j0 = j[ok]
                d = ss[j0] - ss[i0]
                better = (uu[j0] != uu[i0]) & (np.abs(d) < np.abs(lag[o[i0]]))
                lag[o[i0[better]]] = d[better]
                idx[o[i0[better]]] = o[j0[better]]
    return lag, idx


def excess(lag, n, small, flank=(30, 60)):
    """Spikes per 1000 with a different-unit neighbour within |lag|<=small, minus the flank's level per lag."""
    a = np.abs(lag)
    obs = (a <= small).sum()
    per_lag = ((a >= flank[0]) & (a < flank[1])).sum() / (flank[1] - flank[0])
    exp = per_lag * (small + 1)  # |lag| 0..small; roughly, the nearest-neighbour density is ~flat at these lags
    return 1000 * obs / n, 1000 * exp / n


def joint_fit(pairs, s, ci, T4, g_of_unit, a0):
    """For pairs (i, j): least-squares amplitudes of the two templates fitted together, and each alone."""
    out = []
    for i, j in pairs:
        g = g_of_unit[ci[i]]
        ch = chans[g]
        lo = min(s[i], s[j]) - NB
        hi = max(s[i], s[j]) - NB + NS
        x = np.asarray(X[a0 + lo : a0 + hi][:, ch], dtype=np.float64)
        cols = []
        for k in (i, j):
            c = np.zeros_like(x)
            st = s[k] - NB - lo
            c[st : st + NS] = T4[ci[k]]
            cols.append(c.ravel())
        A = np.stack(cols, 1)
        b = x.ravel()
        joint = np.linalg.lstsq(A, b, rcond=None)[0]
        solo = (A.T @ b) / (A * A).sum(0)
        out.append((joint[0], joint[1], solo[0], solo[1]))
    return np.array(out)


g_of_unit = None
a0 = wi * WLEN
for arm in ["circus", "w35", "w25"]:
    z = load(arm)
    s, ci, r, a = z["sample_index"], z["cluster_index"], z["r"], z["a"]
    g_of_unit = z["groups"].astype(int)
    T4 = z["templates4"].astype(np.float64)
    energy = (T4 ** 2).sum((1, 2))
    for label, keep in (("ungated", np.ones(s.size, bool)), ("gated", r >= 0.6)):
        if arm == "circus" and label == "gated":
            continue
        ss, cc, rr, aa = s[keep], ci[keep], r[keep], a[keep]
        lag, idx = nearest_other(ss, cc, g_of_unit)
        e3 = excess(lag, ss.size, 3)
        e7 = excess(lag, ss.size, 7)
        print(f"w{wi} {arm:6s} {label:8s} spikes {ss.size:>9,d}: other-unit neighbour |lag|<=3: {e3[0]:.1f}/1000 "
              f"(flat level {e3[1]:.1f}); <=7: {e7[0]:.1f}/1000 (flat {e7[1]:.1f})", flush=True)
        if label != "ungated" and arm != "circus":
            continue
        # unique close pairs |lag| <= 3, each once
        cand = np.flatnonzero((np.abs(lag) <= 3) & (idx > np.arange(ss.size)))
        cand = cand[(ss[cand] >= NB + 3) & (ss[cand] < WLEN - NS)]
        if cand.size > MAXP:
            cand = rng.choice(cand, MAXP, replace=False)
        pairs = [(i, idx[i]) for i in cand]
        res = joint_fit(pairs, ss, cc, T4, g_of_unit, a0)
        pi = np.array([p[0] for p in pairs]); pj = np.array([p[1] for p in pairs])
        jmin = np.minimum(res[:, 0], res[:, 1])
        weak = np.where(res[:, 0] < res[:, 1], pi, pj)
        strong = np.where(res[:, 0] < res[:, 1], pj, pi)
        ph = jmin < 0.2
        solo_weak = np.where(res[:, 0] < res[:, 1], res[:, 2], res[:, 3])
        e_ratio = energy[cc[weak]] / energy[cc[strong]]
        print(f"   joint refit of {len(pairs)} pairs |lag|<=3: weaker member's joint amplitude median {np.median(jmin):.2f}; "
              f"<0.2 in {100 * ph.mean():.1f} % (<0.1: {100 * (jmin < 0.1).mean():.1f} %); that member's amplitude alone "
              f"median {np.median(solo_weak[ph]) if ph.any() else np.nan:.2f}; its cosine r>=0.6 (passes the gate) in "
              f"{100 * (rr[weak[ph]] >= 0.6).mean() if ph.any() else np.nan:.1f} %; its template energy / partner's, median "
              f"{np.median(e_ratio[ph]) if ph.any() else np.nan:.2f} (all pairs {np.median(e_ratio):.2f})", flush=True)
        # what share of all spikes are such phantoms (scaled from the sample)
        n_close = int(((np.abs(lag) <= 3) & (idx > np.arange(ss.size))).sum())
        print(f"   close pairs |lag|<=3: {n_close:,d}; estimated phantom spikes {ph.mean() * n_close:,.0f} = "
              f"{1000 * ph.mean() * n_close / ss.size:.1f}/1000 spikes; of them passing the gate ~"
              f"{(ph.mean() * n_close * ((rr[weak[ph]] >= 0.6).mean() if ph.any() else 0)):,.0f}", flush=True)
