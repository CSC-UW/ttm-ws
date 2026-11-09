"""Spikes per tenth of each 1 s matching chunk: circus-omp's cut-short passes leave fewer fits late in a chunk.
Read-only on /nvme. Prints counts per tenth and last/first ratios."""
import numpy as np

P = "/nvme/neuropixels/tetrode_data/2026-05-27_09-07-52/sortings_seed42_pcafix/track_eval"
SPAN = range(55, 67)
CH = 30000


def prof(pos):
    h = np.bincount((pos * 10) // CH, minlength=10)[:10]
    return h


def show(name, pos):
    h = prof(pos)
    print(f"{name:34s} n={pos.size:>11,d} tenths/mean: " + " ".join(f"{x / h.mean():.3f}" for x in h)
          + f" | last/first {h[9] / h[0]:.3f}, 2nd half/1st half {h[5:].sum() / h[:5].sum():.3f}")


for arm in ["circus", "w35", "w25", "w35a"]:
    pos_all, pos_g = [], []
    for wi in SPAN:
        z = np.load(f"{P}/wobble_span/span_{arm}/raw/w{wi}.npz")
        s = z["sample_index"] % CH
        pos_all.append(s)
        pos_g.append(s[z["r"] >= 0.6])
    show(f"{arm} raw, span", np.concatenate(pos_all))
    if arm != "circus":
        show(f"{arm} gated r>=0.6, span", np.concatenate(pos_g))
    z = np.load(f"{P}/wobble_span/span_{arm}/raw/w55.npz")
    show(f"{arm} raw, w55 only", z["sample_index"] % CH)

sp = np.load(f"{P}/mp_long_s2000_d170000/assembled_reseed_c12/spikes.npy", mmap_mode="r")
s = np.asarray(sp["sample_index"])
show("June assembled_reseed_c12 (48 h)", s % CH)
sp = np.load(f"{P}/mp_long_s2000_d170000/assembled_reseed_bw_f06/spikes.npy", mmap_mode="r")
s = np.asarray(sp["sample_index"])
show("June B_w wobble f0.6 (48 h)", s % CH)
