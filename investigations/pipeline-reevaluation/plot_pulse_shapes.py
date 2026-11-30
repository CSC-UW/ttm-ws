"""Figures of pulse_shapes.py's bin means: per unit, the four wires side by side in the recording's units, the mean of
its lead events outside pulses scaled to each bin's median scale against the bin's mean, for the in-pulse time bins
and the shortest burst-tail bin.
~/projects/ttm-ws/.venv/bin/python plot_pulse_shapes.py SHAPE_CSV BULK_DIR"""
import pathlib
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

BINS = [("in", "5-15 ms"), ("in", "15-50 ms"), ("in", "50-100 ms"), ("in", "100 ms-offset"), ("tail", "tail <3 ms")]

shape = pd.read_csv(sys.argv[1])
bulk = pathlib.Path(sys.argv[2])
means = np.load(bulk / "bin_means.npz")
units = [u for u in shape.unit.unique() if f"u{u}|in|15-50 ms|M" in means.files]
fig, axes = plt.subplots(len(units), len(BINS), figsize=(3.2 * len(BINS), 1.9 * len(units)), squeeze=False)
for i, u in enumerate(units):
    for j, (s, b) in enumerate(BINS):
        ax = axes[i, j]
        key = f"u{u}|{s}|{b}"
        if f"{key}|M" not in means.files:
            ax.axis("off")
            continue
        r = shape[(shape.unit == u) & (shape.set == s) & (shape.bin == b)].iloc[0]
        M, R = means[f"{key}|M"], means[f"{key}|R"] * r.scale_median
        L = M.shape[0]
        for c in range(M.shape[1]):
            t = np.arange(L) + c * (L + 10)
            ax.plot(t, R[:, c], color="0.6", lw=1.2)
            ax.plot(t, M[:, c], color="C3", lw=1.0)
        ax.set_xticks([])
        ax.set_title(f"unit {u} {r.tetrode}, {b}\nn {r.n}, scale {r.scale_median:.2f}, cos {r.cos:.3f}", fontsize=7)
        ax.tick_params(labelsize=6)
fig.suptitle("grey: outside-pulse lead mean scaled to the bin's median scale; red: bin mean", fontsize=8)
fig.tight_layout()
out = bulk / "pulse_shapes.png"
fig.savefig(out, dpi=110)
print(out)
