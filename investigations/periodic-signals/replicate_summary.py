"""Per tetrode, how far each run compared with compare_cleaned.py is from main: its units' spikes
against main's, the share of main's unit spikes in none of its units (multi-unit unit included), the
share of its unit spikes in none of main's, and the units of each with under 0.8 of their spikes in
the other, so that a run sorted from a changed binary can be set against a replicate (a run sorted
from main's binary with dither_binary.py's 1 count of dither). The columns ending in _np leave out
each run's units flagged periodic, which a subtraction is meant to remove.
~/projects/ttm-ws/.venv/bin/python replicate_summary.py OUT_CSV LABEL=PREFIX [LABEL=PREFIX ...]
PREFIX is compare_cleaned.py's OUT_PREFIX; the rows for TT4 to TT12 together are tetrode "TT4-12", and
those for every tetrode together "all"."""
import sys

import numpy as np
import pandas as pd

CLEAR = [f"TT{k}" for k in range(4, 13)]


def summarize(units):
    runs = list(dict.fromkeys(units.run))
    main_name = "main" if "main" in runs else runs[0]
    other = next(r for r in runs if r != main_name)
    rows = []
    for tet in sorted(set(units.tetrode), key=lambda t: int(t[2:])) + ["TT4-12", "all"]:
        sel = (units.tetrode.isin(CLEAR) if tet == "TT4-12" else units.tetrode.notna() if tet == "all"
               else units.tetrode == tet)
        m, o = units[sel & (units.run == main_name)], units[sel & (units.run == other)]
        ms, os_ = m.spikes.sum(), o.spikes.sum()
        mn, on = m[~m.is_periodic.astype(bool)], o[~o.is_periodic.astype(bool)]
        mns, ons = mn.spikes.sum(), on.spikes.sum()
        rows.append({"tetrode": tet, "main_units": len(m), "units": len(o), "main_spikes": int(ms),
                     "spikes": int(os_), "change": os_ / ms - 1 if ms else np.nan,
                     "main_lost": float(((1 - m.any_held) * m.spikes).sum() / ms) if ms else np.nan,
                     "new": float(((1 - o.any_held) * o.spikes).sum() / os_) if os_ else np.nan,
                     "change_np": ons / mns - 1 if mns else np.nan,
                     "main_lost_np": float(((1 - mn.any_held) * mn.spikes).sum() / mns) if mns else np.nan,
                     "new_np": float(((1 - on.any_held) * on.spikes).sum() / ons) if ons else np.nan,
                     "main_units_under_0.8": int((m.any_held < 0.8).sum()),
                     "units_under_0.8": int((o.any_held < 0.8).sum())})
    return pd.DataFrame(rows)


def main():
    out, pairs = sys.argv[1], [p.split("=", 1) for p in sys.argv[2:]]
    df = pd.concat([summarize(pd.read_csv(f"{p}_units.csv")).assign(comparison=k) for k, p in pairs])
    df = df[["comparison"] + [c for c in df if c != "comparison"]]
    df.round(5).to_csv(out, index=False)
    pd.set_option("display.width", 250)
    pd.set_option("display.max_rows", 500)
    for col in ("change", "change_np", "main_lost", "main_lost_np", "new", "new_np"):
        print(col)
        print(df.pivot(index="tetrode", columns="comparison", values=col)
              .reindex(df.tetrode.drop_duplicates()).round(3).to_string())
    print(df.pivot(index="tetrode", columns="comparison", values=["main_units_under_0.8", "units_under_0.8"])
          .reindex(df.tetrode.drop_duplicates()).to_string())


if __name__ == "__main__":
    main()
