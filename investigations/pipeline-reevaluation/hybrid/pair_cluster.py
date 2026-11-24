"""The look-alike pairs: (a) MountainSort5's clusters on their tetrode in the seed (window 0, before the
merge at cosine 0.95), share of each donor's window-0 spikes held; (b) a linear discriminant
(5-fold) on 12 PCs of the whitened 90-sample snippets of 2,000 isolated spikes of each, next to
unsupervised clusterings on the same 12 PCs: isosplit6 (the C++ package MountainSort5 uses) on the
rows in 3 random orders (its result depends on row order; rows grouped by donor gave one cluster),
SpikeInterface's isosplit (iterative-isosplit's clusterer) at seeds 0 to 2, and a 2-component GMM;
each scored by the best one-cluster-versus-rest agreement with the labels.
~/projects/ttm-ws/.venv/bin/python pair_cluster.py"""
import sys, os
import numpy as np, spikeinterface as si, spikeinterface.sorters as ss
from sklearn.decomposition import PCA
from sklearn.discriminant_analysis import LinearDiscriminantAnalysis as LDA
from sklearn.mixture import GaussianMixture
from sklearn.model_selection import cross_val_score
import isosplit6
from spikeinterface.sortingcomponents.clustering.isosplit_isocut import isosplit
sys.path.insert(0, os.path.expanduser("~/projects/ttm-ws/packages/ttm/src"))
from ttm.carry import whitened_recording
O = "/Volumes/scratch/gfindlay/ttm_pipeline_reeval/hybrid"
W0 = 1800 * 30000
rec = si.load(f"{O}/h2_bp/binary"); rec = rec.remove_channels(["A1_CH22"]) if "A1_CH22" in rec.channel_ids else rec
W = np.load(f"{O}/h2_bp/cx/whitening.npz")["W"]; wr = whitened_recording(rec, W)
g = np.asarray(rec.get_property("group")).astype(int)

def held(t, s, tol=15):
    s = np.sort(s); i = np.clip(np.searchsorted(s, t), 1, len(s) - 1)
    return np.minimum(np.abs(s[i] - t), np.abs(s[i - 1] - t)) <= tol

for a, b, grp in (("d00", "d01", 2), ("d08", "d09", 12)):
    ta0 = np.load(f"{O}/donors/{a}.npz")["truth"]; tb0 = np.load(f"{O}/donors/{b}.npz")["truth"]
    ta0, tb0 = ta0[ta0 < W0], tb0[tb0 < W0]
    srt = ss.read_sorter_folder(f"{O}/h2_bp/cx/seed_sort/by_group/{grp}", register_recording=False)
    print(f"{a}/{b} on group {grp}: {len(ta0):,} and {len(tb0):,} planted spikes in window 0; MountainSort5 clusters:")
    for u in srt.unit_ids:
        st = srt.get_unit_spike_train(u)
        fa, fb = held(ta0, st).mean(), held(tb0, st).mean()
        if max(fa, fb) >= 0.05:
            print(f"   cluster {u}: {len(st):,} spikes, holds {fa:.2f} of {a}, {fb:.2f} of {b}")
    ch = np.asarray(rec.channel_ids)[g == grp]
    ta, tb = ta0[ta0 > 3000], tb0[tb0 > 3000]
    allt = np.sort(np.r_[ta, tb])
    def iso(t):
        i = np.searchsorted(allt, t); prev = allt[np.clip(i - 1, 0, None)]; nxt = allt[np.clip(i + 1, None, len(allt) - 1)]
        return t[(t - prev > 60) & (nxt - t > 60)]
    rng = np.random.default_rng(0)
    ta, tb = rng.choice(iso(ta), 2000, replace=False), rng.choice(iso(tb), 2000, replace=False)
    X = np.stack([wr.get_traces(start_frame=int(t) - 30, end_frame=int(t) + 60, channel_ids=ch).ravel() for t in np.r_[ta, tb]])
    y = np.r_[np.zeros(2000), np.ones(2000)].astype(int)
    Z = PCA(12, random_state=0).fit_transform(X)
    print(f"   LDA on 12 PCs, 5-fold accuracy {cross_val_score(LDA(), Z, y, cv=5).mean():.3f}")
    nrm = np.linalg.norm(X, axis=1)
    print(f"   snippet norm alone (one threshold, best): {max(np.mean((nrm > th) == y) for th in np.percentile(nrm, np.arange(1, 100))):.3f}")
    runs = []
    for r in range(3):
        p = np.random.default_rng(r).permutation(len(Z))
        lab = np.empty(len(Z), int); lab[p] = isosplit6.isosplit6(Z[p].astype(np.float64))
        runs.append((f"isosplit6, row order {r}", lab))
    for sd in range(3):
        runs.append((f"SpikeInterface isosplit, seed {sd}", isosplit(Z.astype(np.float64), seed=sd)))
    runs.append(("GMM, 2 components", GaussianMixture(2, covariance_type="full", random_state=0).fit_predict(Z)))
    for name, lab in runs:
        ks = np.unique(lab)
        best = max(max(np.mean(np.where(lab == k, 0, 1) == y), np.mean(np.where(lab == k, 1, 0) == y)) for k in ks)
        big = sorted([(int((lab == k).sum()), float(np.mean(y[lab == k]))) for k in ks], reverse=True)[:3]
        print(f"   {name}: {len(ks)} clusters, largest " + ", ".join(f"[{n}, {fb:.2f} {b}]" for n, fb in big)
              + f"; best one-vs-rest {best:.3f}")
