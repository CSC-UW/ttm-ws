"""Unit firing rates on either side of the junction of TTM-001-48H's two Open Ephys experiments.

Counts each unit of a sorting in 30 min bins aligned to the junction (frame 3,025,748,403 of the
concatenated store), correlates the log rates of the units active in both bins of each adjacent
pair, and ranks the pair that straddles the junction among all pairs. Also lists units active on
one side of the junction only.

    PYTHONPATH=packages/ttm/src .venv/bin/python subjects/ttm-001/scripts/boundary_rates.py \
        /nvme/neuropixels/tetrode_data/2026-05-27_09-07-52/sortings_carry/main/sorting
"""

import sys

import numpy as np
import spikeinterface as si

JUNCTION = 3_025_748_403
BIN_S = 1800

s = si.load(sys.argv[1])
fs = s.sampling_frequency
sv = s.to_spike_vector()
ids = s.unit_ids
W = int(BIN_S * fs)
edges = JUNCTION + np.arange(-(JUNCTION // W), 1 + (sv["sample_index"].max() - JUNCTION) // W) * W
rates = np.stack([np.bincount(sv["unit_index"][(sv["sample_index"] >= e) & (sv["sample_index"] < e + W)],
                              minlength=len(ids)) for e in edges[:-1]]) / BIN_S
r = np.array([np.corrcoef(*np.log10(rates[[k, k + 1]][:, (rates[k] > 0) & (rates[k + 1] > 0)]))[0, 1]
              for k in range(len(rates) - 1)])
kj = int(np.flatnonzero(edges == JUNCTION)[0]) - 1
pre, post = rates[kj], rates[kj + 1]
both = (pre > 0) & (post > 0)
ratio = post[both] / pre[both]

print(f"{sys.argv[1]}: {len(ids)} units, {BIN_S} s bins aligned to frame {JUNCTION}")
print(f"adjacent pairs: {len(r)}, log-rate r median {np.median(r):.3f}, 5th percentile {np.percentile(r, 5):.3f}")
print(f"pair across the junction: r {r[kj]:.3f}, {int((r < r[kj]).sum()) + 1} lowest of {len(r)}; "
      f"{int(both.sum())} units active on both sides, rate ratio median {np.median(ratio):.2f} "
      f"(5th to 95th percentile {np.percentile(ratio, 5):.2f} to {np.percentile(ratio, 95):.2f})")
print(f"active before the junction only: {[int(u) for u in ids[(pre > 0) & (post == 0)]]}")
print(f"active after the junction only: {[int(u) for u in ids[(pre == 0) & (post > 0)]]}")
print("five lowest pairs (h from the start of the store at the bin edge between them, r):",
      [(round(float(edges[k + 1] / fs / 3600), 2), round(float(r[k]), 3)) for k in np.argsort(r)[:5]])
