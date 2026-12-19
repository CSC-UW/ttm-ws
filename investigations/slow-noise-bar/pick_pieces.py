"""Per window, the first SECONDS-long piece wholly inside one hand-scored bout of the asked state,
MARGIN seconds clear of the bout's ends, of every pulse (onset to offset + 1 s) and of the bad periods
of the given tetrodes.

Usage: pick_pieces.py HYPNOGRAM PULSES BAD_PERIODS OUT.csv KIND:LABEL:WINDOW ... [--tetrodes 4 ... 12]
    [--seconds 60] [--margin 5] [--window-s 1800]
OUT.csv: kind, label, window, offset_s (from the window's start), start_s, end_s.
"""
import argparse

import pandas as pd
from ttm.bad_periods import read_table


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("hypnogram")
    ap.add_argument("pulses")
    ap.add_argument("bad_periods")
    ap.add_argument("out")
    ap.add_argument("pieces", nargs="+")
    ap.add_argument("--tetrodes", type=int, nargs="+", default=list(range(4, 13)))
    ap.add_argument("--seconds", type=float, default=60.0)
    ap.add_argument("--margin", type=float, default=5.0)
    ap.add_argument("--window-s", type=float, default=1800.0)
    a = ap.parse_args()
    h = pd.read_csv(a.hypnogram)
    p = pd.read_csv(a.pulses)
    blocked = list(zip(p.onset_s, p.offset_s + 1.0))
    bad = read_table(a.bad_periods)
    bad = bad[bad.group.isin([t - 1 for t in a.tetrodes])]
    blocked += list(zip(bad.start_s, bad.end_s))
    rows = []
    for spec in a.pieces:
        kind, label, w = spec.split(":")
        w = int(w)
        t0, t1 = w * a.window_s, (w + 1) * a.window_s
        rows.append(dict(kind=kind, label=label, window=w, offset_s=float("nan"), start_s=float("nan"),
                         end_s=float("nan")))
        for b in h[(h.label == label) & (h.end_s > t0) & (h.start_s < t1)].itertuples():
            s = max(b.start_s + a.margin, t0)
            while s + a.seconds <= min(b.end_s - a.margin, t1):
                e = s + a.seconds
                hit = [(x, y) for x, y in blocked if x < e + a.margin and y > s - a.margin]
                if not hit:
                    rows[-1].update(offset_s=s - t0, start_s=s, end_s=e)
                    break
                s = max(y for _, y in hit) + a.margin
            if rows[-1]["start_s"] == rows[-1]["start_s"]:
                break
    pd.DataFrame(rows).to_csv(a.out, index=False)
    print(pd.DataFrame(rows).to_string())


if __name__ == "__main__":
    main()
