"""The dev look-alike pair inside the production seed's MountainSort5 cluster on group 2 (window 0): how well its
two donors' spikes separate depending on where each snippet is cut.

The cluster's spikes held by d00 alone and by d01 alone (a planted spike within 15 samples, as pair_cluster.py) are
cut from the carry's whitened traces (90 samples, -30 to +60) at four times: MountainSort5's spike time; that
time moved to the trough of the cluster's peak wire within 10 samples; that time aligned to the cluster's mean
waveform by cross-correlation over all wires (10 samples, three rounds); and the donor spike's own planted time,
which is where the donor's sort placed it relative to its own template. For each, with d00 at 50 % and 10 % of a
sample of 2,000 d01 spikes (and for MountainSort5's times also at 30 % and 20 %), in three random draws: 5-fold
accuracy of a linear discriminant on 10 principal components (given the labels), and isosplit6 on the same
components in three row orders, as the number of clusters and the best one-cluster-against-the-rest agreement with
the labels.
~/projects/ttm-ws/.venv/bin/python pair_alignment.py"""
import sys

sys.dont_write_bytecode = True

import isosplit6
import numpy as np
import spikeinterface as si
import spikeinterface.sorters as ss
from sklearn.decomposition import PCA
from sklearn.discriminant_analysis import LinearDiscriminantAnalysis as LDA
from sklearn.model_selection import cross_val_score

O = "/Volumes/scratch/gfindlay/ttm_pipeline_reeval/hybrid"
W0, G, NB, NA = 54_000_000, 2, 30, 60

rec = si.load(f"{O}/h2_bp/binary")
W = np.load(f"{O}/h2_bp/cx/whitening.npz")["W"]
grp = np.asarray(rec.get_property("group")).astype(int)
idx = np.flatnonzero(grp == G)
x = rec.get_traces(start_frame=0, end_frame=W0, channel_ids=np.asarray(rec.channel_ids)[idx],
                   return_in_uV=False).astype(np.float32) @ W[np.ix_(idx, idx)].astype(np.float32)
srt = ss.read_sorter_folder(f"{O}/h2_bp/cx/seed_sort/by_group/{G}", register_recording=False)
assert len(srt.unit_ids) == 1
st = np.sort(srt.get_unit_spike_train(srt.unit_ids[0]))
st = st[(st >= NB + 10) & (st < W0 - NA - 10)]


def truth(name):
    t = np.sort(np.load(f"{O}/donors/{name}.npz")["truth"])
    return t[t < W0]


def nearest(t, s):
    i = np.clip(np.searchsorted(s, t), 1, len(s) - 1)
    return np.where(np.abs(s[i] - t) < np.abs(s[i - 1] - t), s[i], s[i - 1])


ta, tb = truth("d00"), truth("d01")
na, nb = nearest(st, ta), nearest(st, tb)
a, b = np.abs(na - st) <= 15, np.abs(nb - st) <= 15
a, b = a & ~b, b & ~a
print(f"cluster: {len(st):,} spikes; d00 alone {a.mean():.3f}, d01 alone {b.mean():.3f}")


def cut(times):
    return np.stack([x[t - NB:t + NA].ravel() for t in times])


m = cut(st).reshape(len(st), NB + NA, -1).mean(0)
c = int(np.argmax(np.abs(m).max(0)))
trough = st + np.array([np.argmin(x[t - 10:t + 11, c]) - 10 for t in st])
cur = st.copy()
for _ in range(3):
    tmpl = cut(cur).reshape(len(cur), NB + NA, -1).mean(0)
    v = np.stack([np.einsum("nlc,lc->n", np.stack([x[t + s - NB:t + s + NA] for t in cur]), tmpl)
                  for s in range(-10, 11)])
    cur = cur + (np.argmax(v, axis=0) - 10)
planted = np.where(a, na, np.where(b, nb, st))
off = cur - planted
print(f"after alignment to the cluster mean, offset from the planted time: d00 median {np.median(off[a]):.0f} "
      f"(sd {off[a].std():.2f}), d01 median {np.median(off[b]):.0f} (sd {off[b].std():.2f}) samples")

for name, times, fracs in (("MountainSort5 time", st, (0.5, 0.3, 0.2, 0.1)), ("trough of the peak wire", trough, (0.5, 0.1)),
                           ("aligned to the cluster mean", cur, (0.5, 0.1)), ("planted time", planted, (0.5, 0.1))):
    X = cut(times)
    for frac in fracs:
        n_b = 2000
        n_a = int(round(n_b * frac / (1 - frac)))
        y = np.r_[np.ones(n_a), np.zeros(n_b)].astype(int)
        for draw in range(3):
            rng = np.random.default_rng(draw)
            sel = np.r_[rng.choice(np.flatnonzero(a), n_a, replace=False),
                        rng.choice(np.flatnonzero(b), n_b, replace=False)]
            Z = PCA(10, random_state=0).fit_transform(X[sel]).astype(np.float64)
            iso = []
            for r in range(3):
                p = np.random.default_rng(r).permutation(len(Z))
                lab = np.empty(len(Z), int)
                lab[p] = isosplit6.isosplit6(Z[p])
                iso.append(f"{len(np.unique(lab))} ({max(((lab == k) == y).mean() for k in np.unique(lab)):.3f})")
            print(f"{name:28s} d00 {frac:.0%}, draw {draw}: discriminant {cross_val_score(LDA(), Z, y, cv=5).mean():.3f}; "
                  f"isosplit6 clusters (agreement) {', '.join(iso)}", flush=True)
