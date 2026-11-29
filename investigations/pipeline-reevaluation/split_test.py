"""A split test on each seed cluster: does re-clustering a MountainSort5 cluster on its own spikes split units
it merged and leave single units whole?

For each MountainSort5 cluster of a seed sort (window 0, before the seed bank's snr floor and merge) with 100
spikes or more: snippets of all its spikes (-30 to +60 samples, the tetrode's wires) from the carry's whitened
traces; principal components (10) fitted on up to 2,000 of them (seeded); isosplit6 on those 2,000 in three
random row orders (its result depends on row order); every spike of the cluster is then given the subcluster
whose centroid is nearest in the component space (row order 0). Subclusters under 5 % of the cluster are
counted but not reported as a split.

Per cluster and subcluster: spikes, share of intervals under 1.5 ms, mean waveform's norm, and for subcluster
pairs the cosine of their mean waveforms and their norm ratio. With --truth, the planted units each holds
(spikes within 15 samples of a planted spike of that unit, as ../hybrid/pair_cluster.py): "sd1" for the SD1
hybrid's donors, "template" for the carry bake-off's template hybrid.
--n-fit and --n-pc change the 2,000 spikes and 10 components; --isolated fits and clusters only spikes with no other
spike of the cluster within 2 ms (60 samples) on either side.
~/projects/ttm-ws/.venv/bin/python split_test.py SEED_DIR OUT_CSV [--truth sd1|template] [--groups 2,12]
    [--n-fit N] [--n-pc N] [--isolated]"""
import argparse
import ast
import json
import os
import sys

sys.dont_write_bytecode = True

import isosplit6
import numpy as np
import pandas as pd
import spikeinterface as si
import spikeinterface.sorters as ss
from sklearn.decomposition import PCA

HYB = "/Volumes/scratch/gfindlay/ttm_pipeline_reeval/hybrid"
TMPL_GT = "/nvme/neuropixels/tetrode_data/2026-10-20_09-02-12/sortings_seed42_pcafix/carry_bakeoff/v2_aligned"
HERE = os.path.dirname(os.path.abspath(__file__))
FS = 30000.0
W0 = int(1800 * FS)
NB, NA = 30, 60
N_FIT, N_PC, MIN_SHARE, TOL = 2000, 10, 0.05, 15


def truth_trains(kind):
    """{name: (group, sorted window-0 frames)} of the planted units."""
    out = {}
    if kind == "sd1":
        d = pd.read_csv(os.path.join(HERE, "hybrid", "donors.csv"))
        for _, r in d.iterrows():
            t = np.sort(np.load(f"{HYB}/donors/{r['name']}.npz")["truth"])
            out[r["name"]] = (int(r["target_group"]), t[t < W0])
    elif kind == "template":
        z = np.load(f"{TMPL_GT}/gt.npz")
        for q in json.load(open(f"{TMPL_GT}/gt_plan.json")):
            t = np.sort(z["frame"][z["unit"] == q["gt"]])
            out[f"GT{q['gt']}"] = (int(q["group"]), t[t < W0])
    return out


def held(t, s):
    if len(s) < 2 or len(t) == 0:
        return np.zeros(len(t), bool)
    i = np.clip(np.searchsorted(s, t), 1, len(s) - 1)
    return np.minimum(np.abs(s[i] - t), np.abs(s[i - 1] - t)) <= TOL


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("seed_dir")
    ap.add_argument("out_csv")
    ap.add_argument("--truth", default=None, choices=["sd1", "template"])
    ap.add_argument("--groups", default=None)
    ap.add_argument("--n-fit", type=int, default=N_FIT)
    ap.add_argument("--n-pc", type=int, default=N_PC)
    ap.add_argument("--isolated", action="store_true")
    a = ap.parse_args()
    inp = json.load(open(f"{a.seed_dir}/carry_params.json"))["inputs"]
    rec = si.load(inp["binary"])
    names = {str(c) for c in ast.literal_eval(inp.get("dropped_channels") or "[]")}
    drop = [c for c in rec.channel_ids if str(c) in names]
    rec = rec.remove_channels(drop) if drop else rec
    W = np.load(f"{a.seed_dir}/whitening.npz")["W"]
    grp = np.asarray(rec.get_property("group")).astype(int)
    off = W[grp[:, None] != grp[None, :]]
    assert np.abs(off).max() == 0, "whitening is not block diagonal by tetrode"
    truth = truth_trains(a.truth) if a.truth else {}
    sort_root = f"{a.seed_dir}/seed_sort/by_group"
    groups = sorted(int(x) for x in os.listdir(sort_root))
    if a.groups:
        groups = [g for g in groups if g in {int(x) for x in a.groups.split(",")}]
    rows = []
    for g in groups:
        srt = ss.read_sorter_folder(f"{sort_root}/{g}", register_recording=False)
        idx = np.flatnonzero(grp == g)
        x = rec.get_traces(start_frame=0, end_frame=W0, channel_ids=np.asarray(rec.channel_ids)[idx],
                           return_in_uV=False).astype(np.float32) @ W[np.ix_(idx, idx)].astype(np.float32)
        planted = {k: t for k, (gg, t) in truth.items() if gg == g}
        for u in srt.unit_ids:
            st = np.sort(srt.get_unit_spike_train(u))
            st = st[(st >= NB) & (st < W0 - NA)]
            if len(st) < 100:
                continue
            X = np.stack([x[t - NB:t + NA].ravel() for t in st])
            rng = np.random.default_rng(0)
            pool = np.arange(len(st))
            if a.isolated:
                pool = pool[np.r_[True, np.diff(st) > 60] & np.r_[np.diff(st) > 60, True]]
            fit = rng.choice(pool, min(a.n_fit, len(pool)), replace=False)
            pca = PCA(a.n_pc, random_state=0).fit(X[fit])
            Z = pca.transform(X[fit]).astype(np.float64)
            labs = []
            for r in range(3):
                p = np.random.default_rng(r).permutation(len(Z))
                lab = np.empty(len(Z), int)
                lab[p] = isosplit6.isosplit6(Z[p])
                labs.append(lab)
            ks = np.unique(labs[0])
            cent = np.stack([Z[labs[0] == k].mean(0) for k in ks])
            Zall = pca.transform(X)
            sub = ks[np.argmin(((Zall[:, None, :] - cent[None]) ** 2).sum(-1), axis=1)]
            n_orders = [len(np.unique(l)) for l in labs]
            share = {k: float((sub == k).mean()) for k in ks}
            big = [k for k in ks if share[k] >= MIN_SHARE]
            mean_all = X.mean(0)
            base = dict(group=g, tetrode=f"TT{g + 1}", cluster=int(u), spikes=len(st),
                        isi_lt_1p5ms=float(np.mean(np.diff(st) < 1.5e-3 * FS)), norm=float(np.linalg.norm(mean_all)),
                        subclusters=len(ks), subclusters_ge_5pct=len(big),
                        subclusters_per_order=" ".join(map(str, n_orders)))
            for name, t in planted.items():
                h = held(t, st)
                if h.mean() >= 0.05:
                    base[f"holds_{name}"] = float(h.mean())
            means = {k: X[sub == k].mean(0) for k in big}
            for k in ks:
                sk = st[sub == k]
                row = dict(base, sub=int(k), sub_share=share[k], sub_spikes=len(sk),
                           sub_isi_lt_1p5ms=float(np.mean(np.diff(sk) < 1.5e-3 * FS)) if len(sk) > 1 else np.nan,
                           sub_norm=float(np.linalg.norm(X[sub == k].mean(0))))
                if k in means and len(big) > 1:
                    others = [j for j in big if j != k]
                    cs = {j: float(means[k] @ means[j] / (np.linalg.norm(means[k]) * np.linalg.norm(means[j])))
                          for j in others}
                    jn = max(cs, key=cs.get)
                    row.update(nearest_sub=int(jn), cos_nearest=cs[jn],
                               norm_ratio_nearest=float(np.linalg.norm(means[k]) / np.linalg.norm(means[jn])))
                for name, t in planted.items():
                    if len(t):
                        row[f"sub_purity_{name}"] = float(held(sk, t).mean()) if len(sk) else np.nan
                        row[f"sub_holds_{name}"] = float(held(t, sk).mean())
                rows.append(row)
            print(f"TT{g + 1} cluster {u}: {len(st):,} spikes -> {len(ks)} subclusters ({len(big)} >= 5 %), "
                  f"orders {n_orders}, shares {[round(share[k], 3) for k in ks]}", flush=True)
    df = pd.DataFrame(rows)
    keep = [c for c in df.columns if not (c.startswith("sub_purity_") or c.startswith("sub_holds_"))
            or (df[c].fillna(0) >= 0.05).any()]
    df[keep].to_csv(a.out_csv, index=False)


if __name__ == "__main__":
    main()
