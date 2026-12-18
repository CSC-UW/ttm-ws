"""One window of two runs' carries (carry/spikes_wNN.npz, accepted fits): of run B's unit's accepted spikes, how
many are within 5 samples of an accepted spike of each of run A's given units, and of none of them.
args: run_a run_b window unit units_a"""
import sys, pathlib, numpy as np
ra, rb, w, u = pathlib.Path(sys.argv[1]), pathlib.Path(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4])
ua = [int(x) for x in sys.argv[5].split(",")]
def acc(run):
    z = np.load(run / "carry" / f"spikes_w{w:02d}.npz")
    ok = z["reason"] == 0
    return z["frame"][ok].astype(np.int64), z["unit"][ok]
fa, la = acc(ra)
fb, lb = acc(rb)
t = np.sort(fb[lb == u])
anyh = np.zeros(t.size, bool)
parts = []
for v in ua:
    s = np.sort(fa[la == v])
    if s.size == 0:
        parts.append(f"{v} 0 (of 0)"); continue
    j = np.clip(np.searchsorted(s, t), 1, s.size - 1) if s.size > 1 else np.zeros(t.size, int)
    d = np.minimum(np.abs(t - s[j]), np.abs(t - s[np.maximum(j - 1, 0)]))
    h = d <= 5
    anyh |= h
    parts.append(f"{v} {h.sum()} (of {s.size})")
print(f"w{w}: {rb.name} {u} accepted {t.size}; within 5 samples of {ra.name}'s " + ", ".join(parts) + f"; of none {(~anyh).sum()}")
