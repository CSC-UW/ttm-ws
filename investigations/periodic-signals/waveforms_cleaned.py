"""What the cleaning takes from each of a run's sorted units.

Usage: ~/projects/ttm-ws/.venv/bin/python waveforms_cleaned.py RUN BINARY CLEANED_BINARY OUT_CSV

Per sorted unit of RUN with 50 spikes or more inside the cleaned binary: the mean over 500 of its spikes (drawn
with seed 0) of 30 samples before to 60 after each spike on its tetrode's channels, from BINARY and from
CLEANED_BINARY. Reported: in µV, the largest peak to peak over channels of each mean (ptp_binary, ptp_cleaned)
and of their difference (ptp_removed); the norm of the difference over the norm of BINARY's mean (removed_rel);
and the projection of CLEANED_BINARY's mean on BINARY's over BINARY's norm squared (kept).
"""
import sys

import numpy as np
import pandas as pd
import spikeinterface as si

BEFORE, AFTER, DRAWN = 30, 60, 500


def main():
    run, bin_a, bin_b, out = sys.argv[1:5]
    s = si.load(run + "/sorting_mua")
    A, B = si.load(bin_a), si.load(bin_b)
    grp = np.asarray(A.get_property("group")).astype(int)
    sg = dict(zip(s.unit_ids, np.asarray(s.get_property("group")).astype(int)))
    mua = dict(zip(s.unit_ids, np.asarray(s.get_property("is_mua")).astype(bool)))
    rng = np.random.default_rng(0)
    n = B.get_num_frames()
    rows = []
    for u in s.unit_ids:
        if mua[u]:
            continue
        t = s.get_unit_spike_train(u)
        t = t[(t >= BEFORE) & (t < n - AFTER)]
        if t.size < 50:
            continue
        t = np.sort(rng.choice(t, min(DRAWN, t.size), replace=False))
        ids = A.channel_ids[grp == sg[u]]
        gain = A.get_channel_gains(channel_ids=ids)
        ma = gain * np.mean([A.get_traces(start_frame=x - BEFORE, end_frame=x + AFTER, channel_ids=ids) for x in t], 0)
        mb = gain * np.mean([B.get_traces(start_frame=x - BEFORE, end_frame=x + AFTER, channel_ids=ids) for x in t], 0)
        d = ma - mb
        rows.append(dict(unit=int(u), tetrode=f"TT{sg[u] + 1}", spikes_drawn=t.size, ptp_binary=np.ptp(ma, 0).max(),
                         ptp_cleaned=np.ptp(mb, 0).max(), ptp_removed=np.ptp(d, 0).max(),
                         removed_rel=np.sqrt((d ** 2).sum() / (ma ** 2).sum()),
                         kept=float((mb * ma).sum() / (ma * ma).sum())))
    df = pd.DataFrame(rows).round(4)
    df.to_csv(out, index=False)
    pd.set_option("display.width", 200)
    pd.set_option("display.max_rows", 300)
    print(df.round(3).to_string(index=False))


if __name__ == "__main__":
    main()
