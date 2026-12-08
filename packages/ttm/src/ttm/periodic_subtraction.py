"""Subtraction of the manifest's periodic signals from the sorting traces, block by block.

:class:`PeriodicSubtractionRecording` wraps the preprocessed recording that ``ttm-sort binary`` writes.
It reads each block of ``block_s`` with ``margin_s`` on each side, returns only the block, and
subtracts each subtractable signal of the manifest's ``periodicSignals``
(:class:`ttm.periodic.PeriodicSignal`):

- a signal on the sample clock (``period_samples``): each channel's mean cycle over the block, with
  cycles counted from frame 0, at every cycle;
- a free-running signal of bursts (``carrier_hz``, ``window_ms``): the block's mean burst at each
  burst. Bursts are the peaks of the ``carrier_hz`` power of ``detection`` (a recording that keeps
  that band, such as the raw store), summed over channels and smoothed over ``detect_smooth_ms``,
  above the median plus ``detect_mad`` times the median absolute deviation and ``min_interval_ms``
  apart. A peak is kept when its interval to a neighbouring peak is within ``train_tolerance_ms`` of
  the signal's periods (``1 / freq_hz``). Each burst's snippet of the traces, ``window_ms`` around its
  peak, is aligned by the shift, up to ``max_shift`` samples, at which the band's power smoothed over
  ``align_smooth_ms`` best matches its mean, in ``align_rounds`` rounds, and the mean burst is
  subtracted there.

Clock signals go first. Each channel's mean cycle and mean burst leave out the cycles and bursts that
overlap its tetrode's bad periods; the detection power is summed over the channels outside their
tetrode's bad periods (scaled to all channels), the threshold is taken where any channel is, and the
alignment's reference leaves out the bursts that overlap any bad period. A channel with fewer than
``min_cycles`` cycles left in a block keeps its cycle there, and a tetrode with fewer than
``min_bursts`` bursts left keeps its bursts, since a mean over N takes 1/N of any spike that falls on
one of them. Where every channel is inside a bad period no burst is found.

On TTM-003's recordings the subtraction removed the units that were mostly a 300-sample cycle or
20.07 Hz bursts. Of spikes added at the bursts of a TTM-003-48H block, to the traces and to the
detection traces, the median kept 0.999 of its size and 0.5 % kept under 0.99, as little as 0.86 on
TT4, where a large spike moved its burst's alignment. In 60 s blocks without bad periods it gives the
cleaned binaries of ``investigations/periodic-signals/clean_binary.py`` to within 1 count; with
bad periods it also finds the bursts that loud periods hid from that script's detection
(``investigations/periodic-signals/README.md``). A 60 s block of 63 channels takes about 5 GB.
"""

from __future__ import annotations

import dataclasses
import json
import math
import pathlib
from typing import TYPE_CHECKING

import numpy as np
import scipy.signal as ss
from spikeinterface.preprocessing.basepreprocessor import (
    BasePreprocessor,
    BasePreprocessorSegment,
)

from ttm.periodic import PeriodicSignal

if TYPE_CHECKING:
    import pandas as pd

STATS_FILENAME = "periodic_subtraction.csv"


@dataclasses.dataclass(frozen=True)
class SubtractionParams:
    block_s: float = 60.0
    margin_s: float = 0.1
    filter_order: int = 4
    detect_smooth_ms: float = 1.0
    detect_mad: float = 10.0
    min_interval_ms: float = 30.0
    train_tolerance_ms: float = 2.0
    max_shift: int = 10
    align_smooth_ms: float = 0.2
    align_rounds: int = 2
    min_bursts: int = 50
    min_cycles: int = 500

    def to_dict(self) -> dict:
        return dataclasses.asdict(self)


def _samples(ms: float, fs: float) -> int:
    return round(ms * fs / 1000.0)


def block_frames(signals: list[PeriodicSignal], fs: float, params: SubtractionParams) -> int:
    """Frames per block: ``block_s`` rounded down to a whole number of every clock signal's period."""
    periods = [s.period_samples for s in signals if s.period_samples is not None]
    unit = math.lcm(*periods) if periods else 1
    n = int(params.block_s * fs) // unit * unit
    if n == 0:
        raise ValueError(f"block_s {params.block_s} is shorter than the clock periods {periods}")
    return n


def _overlap_mask(intervals, start: int, n: int) -> np.ndarray:
    """Frames of ``[start, start + n)`` inside any of ``intervals`` (absolute frames)."""
    m = np.zeros(n, bool)
    for a, b in intervals:
        lo, hi = max(a - start, 0), min(b - start, n)
        if hi > lo:
            m[lo:hi] = True
    return m


def clock_mean(x: np.ndarray, start: int, period: int, good: np.ndarray | None = None,
               min_cycles: int = 1) -> np.ndarray:
    """Each channel's mean cycle of ``x`` (frames x channels, first frame ``start``) over its whole
    cycles; with ``good`` (frames x channels), only over the cycles good at every sample. A channel
    with fewer than ``min_cycles`` such cycles gets zeros."""
    off = (-start) % period
    k = (len(x) - off) // period
    X = x[off:off + k * period].reshape(k, period, -1)
    if good is None:
        return X.mean(0) if k >= max(min_cycles, 1) else np.zeros((period, x.shape[1]), x.dtype)
    w = good[off:off + k * period].reshape(k, period, -1).all(1).astype(np.float64)
    n = w.sum(0)
    m = np.einsum("kpc,kc->pc", X, w, dtype=np.float64)
    return np.divide(m, n, out=np.zeros_like(m), where=n >= max(min_cycles, 1)).astype(x.dtype)


def band_power(det: np.ndarray, band_hz: tuple[float, float], fs: float, order: int = 4,
               good: np.ndarray | None = None) -> np.ndarray:
    """The ``band_hz`` power of ``det`` (frames x channels), summed over channels; with ``good``
    (frames x channels), over the good channels at each frame, scaled to all channels (0 where none
    is good)."""
    sos = ss.butter(order, list(band_hz), btype="bandpass", fs=fs, output="sos")
    b = ss.sosfiltfilt(sos, det, axis=0)
    b *= b
    if good is None:
        return b.sum(1)
    k = good.sum(1)
    return np.divide((b * good).sum(1) * det.shape[1], k, out=np.zeros(len(b)), where=k > 0)


def burst_peaks(power: np.ndarray, fs: float, params: SubtractionParams, lo: int, hi: int,
                exclude: np.ndarray | None = None) -> tuple[np.ndarray, float]:
    """Peaks of ``power`` smoothed over ``detect_smooth_ms`` above the threshold, in ``[lo, hi)``, and
    the threshold, taken over the frames not in ``exclude``."""
    k = max(1, _samples(params.detect_smooth_ms, fs))
    env = np.convolve(power, np.ones(k) / k, "same")
    ref = env if exclude is None else env[~exclude]
    if ref.size == 0:
        return np.zeros(0, np.int64), float("nan")
    med = np.median(ref)
    thr = float(med + params.detect_mad * np.median(np.abs(ref - med)))
    pk, _ = ss.find_peaks(env, height=thr, distance=max(1, int(params.min_interval_ms * fs / 1000.0)))
    return pk[(pk >= lo) & (pk < hi)].astype(np.int64), thr


def train_neighbours(peaks: np.ndarray, fs: float, freq_hz: tuple[float, float],
                     tolerance_ms: float) -> tuple[np.ndarray, np.ndarray]:
    """For each peak, whether the interval to the previous and to the next peak is within
    ``tolerance_ms`` of the periods of ``freq_hz``."""
    tol = tolerance_ms * fs / 1000.0
    lo, hi = fs / freq_hz[1] - tol, fs / freq_hz[0] + tol
    d = np.diff(peaks)
    ok = (d >= lo) & (d <= hi)
    return np.r_[False, ok], np.r_[ok, False]


def _align(env: np.ndarray, peaks: np.ndarray, ref_rows: np.ndarray, before: int, after: int, shift: int,
           rounds: int) -> np.ndarray:
    L = before + after
    win = np.arange(-before - shift, after + shift)
    E = env[peaks[:, None] + win[None, :]]
    shifts = np.zeros(len(peaks), np.int64)
    rows = np.arange(len(peaks))
    for _ in range(rounds):
        cur = E[rows[:, None], shift + shifts[:, None] + np.arange(L)[None, :]]
        ref = cur[ref_rows].mean(0)
        sc = np.stack([E[:, shift + s:shift + s + L] @ ref for s in range(-shift, shift + 1)], -1)
        shifts = sc.argmax(-1) - shift
    return shifts


def _snippet_overlap(mask: np.ndarray, peaks: np.ndarray, lo: int, hi: int) -> np.ndarray:
    cs = np.r_[0, np.cumsum(mask)]
    return cs[peaks + hi] - cs[peaks - lo] > 0


def subtract_bursts(y: np.ndarray, power: np.ndarray, signal: PeriodicSignal, fs: float, params: SubtractionParams,
                    groups: np.ndarray, bad: dict[int, np.ndarray] | None = None,
                    no_detection: np.ndarray | None = None, count: tuple[int, int] | None = None) -> dict:
    """Subtract ``signal``'s mean burst from ``y`` (frames x channels) in place.

    ``power`` is its ``carrier_hz`` power over the same frames, ``groups`` each channel's tetrode,
    ``bad`` ``{group: frames inside its bad periods}`` and ``no_detection`` the frames with no good
    detection channel, left out of the threshold. Each tetrode's mean burst is taken over the kept
    bursts outside its bad periods and subtracted at every kept burst, unless fewer than
    ``min_bursts`` are left. Returns the bursts found and subtracted with their peak in ``count``
    (frames; default all), the threshold, and the tetrodes left as they were."""
    bad = bad or {}
    before, after = _samples(signal.window_ms[0], fs), _samples(signal.window_ms[1], fs)
    S = params.max_shift
    L = before + after
    n = len(y)
    peaks, thr = burst_peaks(power, fs, params, before + S, n - after - S, exclude=no_detection)
    c0, c1 = (0, n) if count is None else count
    inside = lambda pk: int(((pk >= c0) & (pk < c1)).sum())
    stats = {"found": inside(peaks), "subtracted": 0, "threshold": thr, "tetrodes_kept": 0}
    tetrodes = np.unique(groups)
    if peaks.size == 0:
        stats["tetrodes_kept"] = int(tetrodes.size)
        return stats
    prev, nxt = train_neighbours(peaks, fs, signal.freq_hz, params.train_tolerance_ms)
    in_bad = {g: _snippet_overlap(m, peaks, before + S, after + S) for g, m in bad.items()}
    any_bad = np.zeros(peaks.size, bool)
    for v in in_bad.values():
        any_bad |= v
    keep = prev | nxt
    if keep.sum() < params.min_bursts:
        stats["tetrodes_kept"] = int(tetrodes.size)
        return stats
    peaks, any_bad = peaks[keep], any_bad[keep]
    in_bad = {g: v[keep] for g, v in in_bad.items()}
    ka = max(1, _samples(params.align_smooth_ms, fs))
    env = np.convolve(power, np.ones(ka) / ka, "same")
    ref = np.flatnonzero(~any_bad)
    shifts = _align(env, peaks, ref if ref.size >= params.min_bursts else np.arange(peaks.size), before, after, S,
                    params.align_rounds)
    starts = peaks - before + shifts
    Y = y[starts[:, None] + np.arange(L)[None, :]]
    tpl = np.zeros((L, y.shape[1]), np.float32)
    kept = 0
    for g in tetrodes:
        cols = np.flatnonzero(groups == g)
        use = ~in_bad[int(g)] if int(g) in in_bad else np.ones(peaks.size, bool)
        if use.sum() < params.min_bursts:
            kept += 1
            continue
        tpl[:, cols] = Y[use][:, :, cols].mean(0)
    for a in starts:
        y[a:a + L] -= tpl
    stats.update(subtracted=inside(peaks), tetrodes_kept=kept)
    return stats


def _bad_masks(bad_periods: dict, groups: np.ndarray, start: int, n: int) -> tuple[dict, np.ndarray | None]:
    """``{group: frame mask}`` for the groups in ``groups`` with a bad period in the span, and the
    (frames x channels) good mask, None without bad periods."""
    masks = {}
    for g, iv in bad_periods.items():
        if np.any(groups == int(g)):
            m = _overlap_mask(iv, start, n)
            if m.any():
                masks[int(g)] = m
    if not masks:
        return {}, None
    good = np.ones((n, groups.size), bool)
    for g, m in masks.items():
        good[np.ix_(np.flatnonzero(m), np.flatnonzero(groups == g))] = False
    return masks, good


def subtract_block(x: np.ndarray, det: np.ndarray | None, start: int, groups: np.ndarray,
                   signals: list[PeriodicSignal], fs: float, params: SubtractionParams | None = None,
                   bad_periods: dict | None = None, det_groups: np.ndarray | None = None,
                   count: tuple[int, int] | None = None) -> tuple[np.ndarray, dict]:
    """``x`` (frames x channels, first frame ``start``) with ``signals`` subtracted, and per-signal
    counts. ``det`` is the detection traces over the same frames (needed for burst signals),
    ``groups`` and ``det_groups`` each channel's tetrode in ``x`` and ``det`` (``det_groups``
    defaults to ``groups``), ``bad_periods`` ``{group: [(start, end), ...]}`` in frames, and
    ``count`` the frames of ``x`` whose bursts are counted (default all)."""
    params = params or SubtractionParams()
    bad_periods = bad_periods or {}
    groups = np.asarray(groups).astype(int)
    y = np.array(x, dtype=np.float32, copy=True)
    n = len(y)
    stats = {}
    masks, good = _bad_masks(bad_periods, groups, start, n)
    for s in signals:
        if s.period_samples is None:
            continue
        m = clock_mean(y, start, s.period_samples, good, params.min_cycles)
        y -= m[(start + np.arange(n)) % s.period_samples]
        stats[s.name] = {"channels_kept": int((~m.any(0)).sum())}
    bursts = [s for s in signals if s.carrier_hz is not None]
    if bursts:
        if det is None:
            raise ValueError("burst signals need detection traces")
        det = np.asarray(det, np.float32)
        dg = groups if det_groups is None else np.asarray(det_groups).astype(int)
        _, det_good = _bad_masks(bad_periods, dg, start, n)
        no_det = None if det_good is None else ~det_good.any(1)
        for s in bursts:
            power = band_power(det, s.carrier_hz, fs, params.filter_order, det_good)
            stats[s.name] = subtract_bursts(y, power, s, fs, params, groups, masks, no_det, count)
    return y, stats


class PeriodicSubtractionRecording(BasePreprocessor):
    """``recording`` with the subtractable ``signals`` subtracted block by block (module docstring).

    ``detection`` has ``recording``'s frames and keeps the bursts' carrier bands (needed only with a
    burst signal). ``bad_periods`` is ``{group: [(start_frame, end_frame), ...]}``. With ``stats_dir``,
    each computed block writes its counts to ``stats_dir/block_<start frame>.json``
    (:func:`collect_stats`). Reading a span computes every block it touches whole; the last block read
    is kept, so reads in blocks of :attr:`block_frames` from frame 0 compute each block once.
    """

    def __init__(self, recording, detection, signals, bad_periods=None, params=None, stats_dir=None,
                 dtype="float32"):
        sigs = [s if isinstance(s, PeriodicSignal) else PeriodicSignal(**_tuples(s)) for s in signals]
        sigs = [s for s in sigs if s.subtractable]
        if not sigs:
            raise ValueError("no subtractable periodic signal")
        p = params if isinstance(params, SubtractionParams) else SubtractionParams(**(params or {}))
        if isinstance(bad_periods, dict):
            rows = [[int(g), int(a), int(b)] for g, iv in bad_periods.items() for a, b in iv]
        else:
            rows = [[int(g), int(a), int(b)] for g, a, b in (bad_periods or [])]
        assert recording.get_num_segments() == 1, "one segment"
        fs = recording.get_sampling_frequency()
        if any(s.carrier_hz is not None for s in sigs):
            if detection is None:
                raise ValueError("burst signals need a detection recording")
            if detection.get_num_frames() != recording.get_num_frames() or detection.get_sampling_frequency() != fs:
                raise ValueError("detection must have the recording's frames and sampling frequency")
        BasePreprocessor.__init__(self, recording, dtype=dtype)
        self.block_frames = block_frames(sigs, fs, p)
        groups = np.asarray(recording.get_property("group")).astype(int)
        det_groups = None if detection is None else np.asarray(detection.get_property("group")).astype(int)
        bad = {}
        for g, a, b in rows:
            bad.setdefault(g, []).append((a, b))
        self.add_recording_segment(PeriodicSubtractionSegment(
            recording.segments[0], None if detection is None else detection.segments[0], groups, det_groups, sigs,
            p, bad, fs, self.block_frames, round(p.margin_s * fs), None if stats_dir is None else str(stats_dir),
            np.dtype(dtype)))
        self._kwargs = {"recording": recording, "detection": detection,
                        "signals": [dataclasses.asdict(s) for s in sigs], "bad_periods": rows,
                        "params": p.to_dict(), "stats_dir": None if stats_dir is None else str(stats_dir),
                        "dtype": str(np.dtype(dtype))}


def _tuples(d: dict) -> dict:
    return {k: (tuple(v) if isinstance(v, list) else v) for k, v in d.items()}


class PeriodicSubtractionSegment(BasePreprocessorSegment):
    def __init__(self, parent_segment, detection_segment, groups, det_groups, signals, params, bad, fs, block,
                 margin, stats_dir, dtype):
        BasePreprocessorSegment.__init__(self, parent_segment)
        self.det = detection_segment
        self.groups, self.det_groups, self.signals, self.params, self.bad = groups, det_groups, signals, params, bad
        self.fs, self.block, self.margin, self.stats_dir, self.dtype = fs, block, margin, stats_dir, dtype
        self._last = (None, None)

    def _compute(self, b0: int) -> np.ndarray:
        if self._last[0] == b0:
            return self._last[1]
        n = self.parent_recording_segment.get_num_samples()
        a, e = max(0, b0 - self.margin), min(n, b0 + self.block + self.margin)
        x = self.parent_recording_segment.get_traces(a, e, slice(None))
        det = None if self.det is None else self.det.get_traces(a, e, slice(None))
        i0, i1 = b0 - a, min(b0 + self.block, e) - a
        y, stats = subtract_block(x, det, a, self.groups, self.signals, self.fs, self.params, self.bad,
                                  self.det_groups, (i0, i1))
        y = y[i0:i1]
        if self.stats_dir is not None:
            d = pathlib.Path(self.stats_dir)
            d.mkdir(parents=True, exist_ok=True)
            (d / f"block_{b0:012d}.json").write_text(json.dumps({"start_frame": b0, **stats}))
        self._last = (b0, y)
        return y

    def get_traces(self, start_frame, end_frame, channel_indices):
        parts = []
        for b0 in range(start_frame // self.block * self.block, end_frame, self.block):
            y = self._compute(b0)
            parts.append(y[max(start_frame, b0) - b0:min(end_frame, b0 + self.block) - b0])
        out = np.concatenate(parts) if len(parts) > 1 else parts[0].copy()
        if channel_indices is not None:
            out = out[:, channel_indices]
        return out.astype(self.dtype, copy=False)


def collect_stats(stats_dir, out_csv) -> pd.DataFrame:
    """One row per block from the ``block_*.json`` files of ``stats_dir``, written to ``out_csv``;
    removes the files and the folder when it holds nothing else."""
    import pandas as pd

    d = pathlib.Path(stats_dir)
    files = sorted(d.glob("block_*.json"))
    rows = []
    for f in files:
        rec = json.loads(f.read_text())
        row = {"start_frame": rec.pop("start_frame")}
        for name, vals in rec.items():
            row.update({f"{name}_{k}": v for k, v in vals.items()})
        rows.append(row)
    df = pd.DataFrame(rows).sort_values("start_frame").reset_index(drop=True) if rows else pd.DataFrame()
    df.to_csv(out_csv, index=False)
    for f in files:
        f.unlink()
    if d.exists() and not any(d.iterdir()):
        d.rmdir()
    return df
