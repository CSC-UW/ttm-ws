"""The laser pulses and shams of a first-and-last-hour sleep deprivation session, from the TTL.

Reads the acquisition-board TTL events of the session's one recording (the protocol is
``docs/plans/2026-11-06_sd_first_last_hour_stimulation.md``), pairs each line's rising and falling
edges, and splits the events into windows at gaps over 10 min. Session seconds are relative to the
first acquisition-board sample, as in ``stim_trains.py``. Writes

  results/sd_events_<session>.csv    one row per event: window (from 1), index (from 0 in each
                                     window), type (pulse or sham), line, onset_s, offset_s, width_ms,
                                     onset_local
  results/sd_events_<session>.json   the checks: per window and type the count, the shortest interval
                                     between events, each line's widths, and how far the second
                                     window's schedule departs from the first's
  results/laser_pulses_<session>.csv the pulses, in the form ``ttm-sort --pulses`` reads

Usage: python subjects/ttm-003/scripts/sd_events.py --subject TTM-003 --experiment TTM-003-SD1 \\
           --laser-line 1 --sham-line 3
"""

from __future__ import annotations

import argparse
import datetime as dt
import json
import pathlib
from zoneinfo import ZoneInfo

import numpy as np
import pandas as pd
from ttm.cli._common import add_experiment_args, experiment_from_args

RESULTS = pathlib.Path(__file__).resolve().parents[1] / "results"
STREAM = "Acquisition_Board-101.acquisition_board"
FS = 30000.0
WINDOW_GAP_S = 600.0


def line_events(ttl: pathlib.Path, line: int, first: int) -> pd.DataFrame:
    st, sn = np.load(ttl / "states.npy"), np.load(ttl / "sample_numbers.npy")
    on, off = sn[st == line], sn[st == -line]
    if on.size != off.size or np.any(off < on):
        raise ValueError(f"line {line}: {on.size} rising and {off.size} falling edges do not pair")
    return pd.DataFrame({"line": line, "onset_s": (on - first) / FS, "offset_s": (off - first) / FS,
                         "width_ms": (off - on) / FS * 1000})


def software_start(rec: pathlib.Path) -> dt.datetime:
    for row in (rec / "sync_messages.txt").read_text().splitlines():
        if row.startswith("Software Time"):
            return dt.datetime.fromtimestamp(int(row.split(":")[1].split()[0]) / 1000, dt.UTC)
    raise ValueError(f"no Software Time in {rec / 'sync_messages.txt'}")


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    add_experiment_args(ap)
    ap.add_argument("--laser-line", type=int, required=True)
    ap.add_argument("--sham-line", type=int, required=True)
    a = ap.parse_args()
    exp = experiment_from_args(a)
    recs = sorted(pathlib.Path(exp.acquisition_dir).glob("Record Node */experiment*/recording*"))
    if len(recs) != 1:
        raise ValueError(f"expected one recording, found {[str(r) for r in recs]}")
    rec = recs[0]
    first = int(np.load(rec / "continuous" / STREAM / "sample_numbers.npy", mmap_mode="r")[0])
    ttl = rec / "events" / STREAM / "TTL"
    ev = pd.concat([line_events(ttl, a.laser_line, first).assign(type="pulse"),
                    line_events(ttl, a.sham_line, first).assign(type="sham")]).sort_values("onset_s", kind="stable")
    ev["window"] = np.r_[0, np.cumsum(np.diff(ev.onset_s.to_numpy()) > WINDOW_GAP_S)] + 1
    ev["index"] = ev.groupby("window").cumcount()
    t0 = software_start(rec)
    tz = ZoneInfo(exp.timezone)
    ev["onset_local"] = [(t0 + dt.timedelta(seconds=float(s))).astimezone(tz).strftime("%Y-%m-%d %H:%M:%S.%f")[:-3]
                         for s in ev.onset_s]
    ev = ev[["window", "index", "type", "line", "onset_s", "offset_s", "width_ms", "onset_local"]]

    checks = {"session": exp.session, "laser_line": a.laser_line, "sham_line": a.sham_line, "windows": {}}
    for w, g in ev.groupby("window"):
        gap = np.diff(g.onset_s.to_numpy())
        checks["windows"][int(w)] = {
            "first_onset_local": g.onset_local.iloc[0], "last_onset_local": g.onset_local.iloc[-1],
            "span_s": round(float(g.onset_s.iloc[-1] - g.onset_s.iloc[0]), 3),
            "counts": g.type.value_counts().to_dict(),
            "shortest_interval_s": round(float(gap.min()), 4) if gap.size else None,
            "width_ms": {t: {"median": round(float(h.width_ms.median()), 3), "min": round(float(h.width_ms.min()), 3),
                             "max": round(float(h.width_ms.max()), 3)} for t, h in g.groupby("type")}}
    wins = [g for _, g in ev.groupby("window")]
    if len(wins) == 2 and len(wins[0]) == len(wins[1]):
        rel = [g.onset_s.to_numpy() - g.onset_s.iloc[0] for g in wins]
        checks["second_window_vs_first"] = {
            "same_types_in_order": bool((wins[0].type.to_numpy() == wins[1].type.to_numpy()).all()),
            "largest_onset_difference_ms": round(float(np.abs(rel[1] - rel[0]).max() * 1000), 3),
            "start_difference_s": round(float(wins[1].onset_s.iloc[0] - wins[0].onset_s.iloc[0]), 3)}
    RESULTS.mkdir(exist_ok=True)
    ev.to_csv(RESULTS / f"sd_events_{exp.session}.csv", index=False, float_format="%.6f")
    (RESULTS / f"sd_events_{exp.session}.json").write_text(json.dumps(checks, indent=2) + "\n")
    ev.loc[ev.type == "pulse", ["onset_s", "offset_s"]].to_csv(RESULTS / f"laser_pulses_{exp.session}.csv",
                                                              index=False, float_format="%.6f")
    print(json.dumps(checks, indent=2))


if __name__ == "__main__":
    main()
