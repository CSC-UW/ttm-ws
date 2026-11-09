"""June circus-omp stage-1 sorting: per tetrode, fits in the last tenth of each 1 s chunk over the first tenth."""
import numpy as np
P = "/nvme/neuropixels/tetrode_data/2026-05-27_09-07-52/sortings_seed42_pcafix/track_eval/mp_long_s2000_d170000"
for name in ["assembled_reseed_c12", "assembled_reseed_bw_f06"]:
    sp = np.load(f"{P}/{name}/spikes.npy", mmap_mode="r")
    s = np.asarray(sp["sample_index"]) % 30000
    u = np.asarray(sp["unit_index"])
    g = np.load(f"{P}/{name}/properties/group.npy")
    tg = g[u]
    out = []
    for t in np.unique(tg):
        h = np.bincount((s[tg == t] * 10) // 30000, minlength=10)
        out.append((int(t), h[9] / h[0], h.sum()))
    print(name, " ".join(f"T{t}:{r:.3f}" for t, r, n in out))
