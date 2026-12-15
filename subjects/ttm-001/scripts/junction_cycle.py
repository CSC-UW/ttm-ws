"""The 300-sample cycle left in TTM-001-48H's subtracted binary at the junction of its two experiments.

ttm-sort's binary stage subtracts each 60 s block's mean 300-sample cycle, phased by the frame count.
The block from frame 3,024,000,000 holds the junction (frame 3,025,748,403), so its last 1.72 s, the
start of the second experiment, get the mean taken mostly over the first. This prints each channel's
mean cycle over that span (and a 301-sample control) as peak to peak over the channel's noise sd
(MAD), next to 1.72 s spans elsewhere.

    PYTHONPATH=packages/ttm/src .venv/bin/python subjects/ttm-001/scripts/junction_cycle.py \
        /nvme/neuropixels/tetrode_data/2026-05-27_09-07-52/sortings_carry/main/binary
"""

import sys

import numpy as np
import spikeinterface as si

rec = si.load(sys.argv[1])
J, B1 = 3_025_748_403, 3_025_800_000
n = B1 - J
spans = {
    "second experiment's part of the junction block": (J, B1),
    "last 1.72 s of the first experiment": (J - n, J),
    "first 1.72 s of the next block": (B1, B1 + n),
    "1.72 s from 30 s into the next block": (B1 + 900_000, B1 + 900_000 + n),
    "first 1.72 s of block 1600": (1600 * 1_800_000, 1600 * 1_800_000 + n),
}
print(f"{sys.argv[1]}: spans of {n} frames ({n / rec.sampling_frequency:.2f} s)")
for name, (a, b) in spans.items():
    x = rec.get_traces(start_frame=a, end_frame=b).astype(np.float64)
    sd = np.median(np.abs(x - np.median(x, 0)), 0) / 0.6745
    for period in (300, 301):
        ph = (a + np.arange(len(x))) % period
        m = np.stack([x[ph == k].mean(0) for k in range(period)])
        p2p = (m.max(0) - m.min(0)) / sd
        print(f"{name}, period {period}: peak to peak / noise sd median {np.median(p2p):.2f}, "
              f"max {p2p.max():.2f} on {rec.channel_ids[p2p.argmax()]}")
