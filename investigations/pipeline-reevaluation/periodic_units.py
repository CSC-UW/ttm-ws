"""Lock of each unit's spikes to the 100 Hz clock cycle and to the 20.07 Hz bursts.

Usage: python periodic_units.py OUT_CSV LABEL=SORTING_FOLDER [...]

Per unit, in 300 s blocks with 50 spikes or more (at most 1000 spikes drawn per
block): the resultant length at 100 Hz on the sample clock (frame mod 300), the
best resultant length over 20.040 to 20.090 Hz in steps of 0.0005 Hz, and the
same over 21.275 to 21.325 Hz as a control; each the median over blocks. Also
the share of intervals of 1 to 60 ms within 0.3 ms of a multiple of 10 ms, and
the share of all intervals within 48.3 to 51.7 ms.
"""

import sys

import numpy as np
import pandas as pd
import spikeinterface as si

BLOCK_S = 300.0
MIN_SPIKES = 50
MAX_SPIKES = 1000
BURST_HZ = np.arange(20.040, 20.0901, 0.0005)
CONTROL_HZ = np.arange(21.275, 21.3251, 0.0005)


def best_r(t, freqs):
    return np.abs(np.exp(2j * np.pi * np.outer(freqs, t)).mean(1)).max()


def unit_row(frames, fs, rng):
    t = frames / fs
    edges = np.arange(0, t[-1] + BLOCK_S, BLOCK_S)
    idx = np.searchsorted(t, edges)
    r100, r20, rc = [], [], []
    for a, b in zip(idx[:-1], idx[1:]):
        if b - a < MIN_SPIKES:
            continue
        sel = np.arange(a, b)
        if sel.size > MAX_SPIKES:
            sel = np.sort(rng.choice(sel, MAX_SPIKES, replace=False))
        r100.append(np.abs(np.exp(2j * np.pi * (frames[sel] % 300) / 300).mean()))
        r20.append(best_r(t[sel], BURST_HZ))
        rc.append(best_r(t[sel], CONTROL_HZ))
    isi = np.diff(t) * 1e3
    short = isi[(isi >= 1) & (isi <= 60)]
    return dict(
        blocks=len(r100),
        r_clock_100hz=np.median(r100) if r100 else np.nan,
        r_burst_20hz=np.median(r20) if r20 else np.nan,
        r_control_21hz=np.median(rc) if rc else np.nan,
        share_isi_10ms=np.mean(np.abs(short - 10 * np.round(short / 10)) <= 0.3) if short.size else np.nan,
        share_isi_49_8ms=np.mean((isi >= 48.3) & (isi <= 51.7)) if isi.size else np.nan,
    )


def main(out_csv, specs):
    rng = np.random.default_rng(0)
    rows = []
    for spec in specs:
        label, folder = spec.split("=", 1)
        s = si.load(folder)
        fs = s.get_sampling_frequency()
        assert fs == 30000.0, fs
        groups = s.get_property("group")
        for i, u in enumerate(s.unit_ids):
            frames = s.get_unit_spike_train(u).astype(np.int64)
            row = dict(run=label, unit=u, tetrode=f"TT{int(groups[i]) + 1}", n=frames.size)
            if frames.size >= MIN_SPIKES:
                row |= unit_row(frames, fs, rng)
            rows.append(row)
        print(label, len(s.unit_ids), "units", flush=True)
    df = pd.DataFrame(rows).round(3)
    df.to_csv(out_csv, index=False)
    return df


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2:])
