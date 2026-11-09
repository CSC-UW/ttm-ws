"""Per window: of the circus re-run's stage-1 spikes, the share that a wobble arm (gated) has on the same unit within
10 frames, on another unit of the tetrode instead, or not at all. Window 55 has the same bank in every arm, so
what moves there is the matcher; later windows add each arm's own re-estimated bank. Read-only on /nvme."""
import numpy as np

P = "/nvme/neuropixels/tetrode_data/2026-05-27_09-07-52/sortings_seed42_pcafix/track_eval/wobble_span"
TOL = 10


def near(q, ref):
    if ref.size == 0:
        return np.zeros(q.size, bool)
    i = np.searchsorted(ref, q)
    lo = np.abs(q - ref[np.clip(i - 1, 0, ref.size - 1)]) <= TOL
    hi = np.abs(ref[np.clip(i, 0, ref.size - 1)] - q) <= TOL
    return lo | hi


for arm in ["w35", "w35a"]:
    for wi in [55, 56, 58, 61, 66]:
        c = np.load(f"{P}/span_circus/raw/w{wi}.npz")
        w = np.load(f"{P}/span_{arm}/raw/w{wi}.npz")
        cid, wid = c["ids"], w["ids"]
        common = np.intersect1d(cid, wid)
        cs, cu = c["sample_index"], cid[c["cluster_index"]]
        k = w["r"] >= 0.6
        ws, wu = w["sample_index"][k], wid[w["cluster_index"][k]]
        grp = dict(zip(cid.tolist(), c["groups"].tolist()))
        grp.update(dict(zip(wid.tolist(), w["groups"].tolist())))
        tot = shared = moved = 0
        for u in common:
            q = np.sort(cs[cu == u])
            same = near(q, np.sort(ws[wu == u]))
            others = [v for v in wid if v != u and grp[v] == grp[u]]
            oth = near(q, np.sort(ws[np.isin(wu, others)])) if others else np.zeros(q.size, bool)
            tot += q.size
            shared += same.sum()
            moved += (~same & oth).sum()
        print(f"{arm} w{wi}: circus spikes {tot:,d}: same unit {100 * shared / tot:.1f} %, "
              f"another unit of the tetrode only {100 * moved / tot:.1f} %, neither {100 * (tot - shared - moved) / tot:.1f} %",
              flush=True)
