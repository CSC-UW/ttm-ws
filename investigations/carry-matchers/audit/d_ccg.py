"""Same-tetrode pair correlogram centre/flank ratios on Track G's raw stage-1 output (as 08_gate_or_matcher.py:
|lag| <= 1.5 ms over 5 to 25 ms, pairs with >= 30 flank coincidences, pooled over the span's windows), and the
same with lags within 0.25 ms left out of the centre (width 2.5 ms). Read-only on /nvme."""
import numpy as np

P = "/nvme/neuropixels/tetrode_data/2026-05-27_09-07-52/sortings_seed42_pcafix/track_eval/wobble_span"
FS = 30000.0
MAX = int(25 * FS / 1000)


def lags(a, b):
    lo = np.searchsorted(b, a - MAX)
    hi = np.searchsorted(b, a + MAX)
    parts = [b[s:e] - t for t, s, e in zip(a, lo, hi) if e > s]
    return np.concatenate(parts) if parts else np.zeros(0, np.int64)


for arm in ["circus", "w35", "w25", "w35a"]:
    for label in (["ungated"] if arm == "circus" else ["ungated", "gated"]):
        acc = {}
        for wi in range(55, 67):
            z = np.load(f"{P}/span_{arm}/raw/w{wi}.npz")
            s, ci, r = z["sample_index"], z["cluster_index"], z["r"]
            if label == "gated":
                s, ci = s[r >= 0.6], ci[r >= 0.6]
            ids, groups = z["ids"], z["groups"]
            tr = {k: np.sort(s[ci == k]) for k in range(len(ids))}
            for i in range(len(ids)):
                for j in range(i + 1, len(ids)):
                    if groups[i] != groups[j] or tr[i].size == 0 or tr[j].size == 0:
                        continue
                    l = np.abs(lags(tr[i], tr[j])) / FS * 1000
                    v = np.array([(l <= 1.5).sum(), ((l > 0.25) & (l <= 1.5)).sum(), (l <= 0.25).sum(),
                                  ((l >= 5) & (l <= 25)).sum()])
                    key = (int(ids[i]), int(ids[j]))
                    acc[key] = acc.get(key, 0) + v
        v = np.array([x for x in acc.values() if x[3] >= 30], float)
        full = (v[:, 0] / 3.0) / (v[:, 3] / 40.0)
        outer = (v[:, 1] / 2.5) / (v[:, 3] / 40.0)
        inner = (v[:, 2] / 0.5) / (v[:, 3] / 40.0)
        print(f"{arm:6s} {label:8s} pairs {len(v)}: centre/flank median {np.median(full):.3f} (<0.3: {(full < 0.3).sum()}); "
              f"0.25-1.5 ms only {np.median(outer):.3f} (<0.3: {(outer < 0.3).sum()}); within 0.25 ms {np.median(inner):.3f}",
              flush=True)
