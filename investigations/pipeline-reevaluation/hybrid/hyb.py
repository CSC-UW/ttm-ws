"""Settings and helpers shared by the SD1 hybrid's scripts (README.md)."""
import json
import os

import numpy as np

TD = "/nvme/neuropixels/tetrode_data"
OUT = "/Volumes/scratch/gfindlay/ttm_pipeline_reeval/hybrid"
HERE = os.path.dirname(os.path.abspath(__file__))
TTM_WS = os.path.expanduser("~/projects/ttm-ws")
SESSIONS = {"TTM-003-48H": "2026-10-20_09-02-12", "TTM-003-48H-2": "2026-11-03_09-01-38",
            "TTM-003-SD1": "2026-11-07_09-29-59"}
DONORS = ("TTM-003-48H", "TTM-003-48H-2")
TARGET = "TTM-003-SD1"
FS = 30000
DONOR_START_S = 24 * 3600      # the donor second that lands on the target's frame 0
PRE, POST = 70, 100            # a donor spike's cut, [frame - PRE, frame + POST): the 90-sample template plus 40 each side
TAPER = 40                     # raised-cosine samples at each end of a cut segment
PAD = 8                        # zeros each side of a segment before the fractional wire shift
DONOR_HP = 150.0               # donor high-pass (Hz), well below the target's 300 Hz
PULSE_POST_MS = 100.0          # donor spikes from a pulse's onset to this long after its offset are not used


def main_run(session):
    return f"{TD}/{SESSIONS[session]}/sortings_carry/main"


def store_path(session):
    s = SESSIONS[session]
    return f"{TD}/{s}/{s}.blosc-zstd.zarr"


def run_inputs(session):
    return json.load(open(f"{main_run(session)}/carry_params.json"))["inputs"]


def dropped(session):
    s = run_inputs(session)["dropped_channels"]
    return [c.strip(" '") for c in s.strip("[]").split(",") if c.strip()]


def pulses_path(session):
    return f"{TTM_WS}/{run_inputs(session)['pulses']}"


def bad_periods_path(session):
    return run_inputs(session)["bad_periods"]


def merge(iv):
    out = []
    for a, b in sorted(iv):
        if out and a <= out[-1][1]:
            out[-1][1] = max(out[-1][1], b)
        else:
            out.append([a, b])
    m = np.array(out, np.int64).reshape(-1, 2)
    return m[:, 0], m[:, 1]


def excluded(session, group, pulses=True):
    """Sorted, merged (starts, ends) in frames: the tetrode's bad periods and, with ``pulses``, every laser
    pulse from onset to PULSE_POST_MS after offset."""
    import pandas as pd

    bp = pd.read_csv(bad_periods_path(session))
    bp = bp[bp["group"] == group]
    iv = [(int(np.floor(a * FS)), int(np.ceil(b * FS))) for a, b in zip(bp.start_s, bp.end_s)]
    if pulses:
        p = pd.read_csv(pulses_path(session))
        post = int(PULSE_POST_MS * 1e-3 * FS)
        iv += [(int(a * FS), int(b * FS) + post) for a, b in zip(p.onset_s, p.offset_s)]
    return merge(iv)


def overlaps(starts, n, ex_s, ex_e):
    """Whether [start, start + n) meets one of the sorted, disjoint intervals [ex_s, ex_e)."""
    starts = np.asarray(starts)
    n = np.broadcast_to(np.asarray(n), starts.shape)
    if len(ex_s) == 0:
        return np.zeros(len(starts), bool)
    i = np.searchsorted(ex_s, starts + n - 1, side="right") - 1
    return (i >= 0) & (starts < ex_e[np.clip(i, 0, None)])


def inside(frames, ex_s, ex_e):
    return overlaps(frames, 1, ex_s, ex_e)


def group_channels(rec, group):
    """Channel ids of ``group`` in the recording's order."""
    g = np.asarray(rec.get_property("group")).astype(int)
    return np.asarray(rec.channel_ids)[g == group]


def taper(n):
    """Weights for a segment of n samples: a raised cosine over TAPER samples at each end."""
    w = np.ones(n)
    up = 0.5 * (1 - np.cos(np.pi * (np.arange(TAPER) + 0.5) / TAPER))
    k = min(TAPER, n // 2)
    w[:k] = up[:k]
    w[n - k:] = up[:k][::-1]
    return w
