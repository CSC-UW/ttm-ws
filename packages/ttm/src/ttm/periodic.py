"""Lock of each unit's spikes to periodic signals that are not neurons.

A recording can carry signals that repeat on a schedule, and a sorter fits whatever recurs. The
experiment manifest's ``periodicSignals`` names them (:class:`PeriodicSignal`): a signal synchronous
with the sample clock by its period in samples, a free-running one by the band its frequency stays
in. ``periodic_locks`` measures, per unit and in blocks of ``block_s``, the resultant length of the
unit's spikes at the signal's phase: for a clock signal the phase is the frame modulo the period;
for a free-running one it takes the best frequency in the band, in steps of ``freq_step_hz``. A
control repeats each measurement at the signal's frequencies times ``control_ratio``. Each value is
the median over the blocks with ``min_spikes`` or more spikes, at most ``max_spikes`` drawn from each.
A unit locked to any signal at ``threshold`` or more is periodic (``is_periodic``).

On TTM-003's recordings, units on the tetrodes with clear units were at 0.036 or less to a 100 Hz
cycle on the clock and at 0.074 or less to 20.07 Hz bursts, against 0.075 or less at the control;
units following either signal were at 0.6 to 1.0
(``investigations/pipeline-reevaluation/README.md``).
"""

from __future__ import annotations

import dataclasses
import json
import pathlib
import time

import numpy as np
import pandas as pd

LOCKS_FILENAME = "periodic_locks.csv"
PARAMS_FILENAME = "periodic_params.json"


@dataclasses.dataclass(frozen=True)
class PeriodicSignal:
    """One periodic signal: ``period_samples`` for a signal on the sample clock, ``freq_hz`` (low,
    high) for a free-running one; exactly one of the two.

    A free-running signal of short bursts can also give ``carrier_hz`` (low, high), the band its
    bursts are found in, and ``window_ms`` (before, after), the span around a burst's power peak
    that holds it; with both, :mod:`ttm.periodic_subtraction` subtracts it (``subtractable``), as it
    does every clock signal."""

    name: str
    period_samples: int | None = None
    freq_hz: tuple[float, float] | None = None
    note: str = ""
    carrier_hz: tuple[float, float] | None = None
    window_ms: tuple[float, float] | None = None

    def __post_init__(self):
        if (self.period_samples is None) == (self.freq_hz is None):
            raise ValueError(f"periodic signal {self.name!r} needs exactly one of period_samples and freq_hz")
        if self.period_samples is not None and self.period_samples < 2:
            raise ValueError(f"periodic signal {self.name!r}: period_samples must be 2 or more")
        if self.freq_hz is not None and not 0 < self.freq_hz[0] < self.freq_hz[1]:
            raise ValueError(f"periodic signal {self.name!r}: freq_hz must be (low, high) with 0 < low < high")
        if (self.carrier_hz is None) != (self.window_ms is None):
            raise ValueError(f"periodic signal {self.name!r}: carrier_hz and window_ms go together")
        if self.carrier_hz is not None:
            if self.freq_hz is None:
                raise ValueError(f"periodic signal {self.name!r}: carrier_hz is for a free-running signal (freq_hz)")
            if not 0 < self.carrier_hz[0] < self.carrier_hz[1]:
                raise ValueError(f"periodic signal {self.name!r}: carrier_hz must be (low, high) with 0 < low < high")
            if not (self.window_ms[0] > 0 and self.window_ms[1] > 0):
                raise ValueError(f"periodic signal {self.name!r}: window_ms must be (before, after), both above 0")

    @property
    def subtractable(self) -> bool:
        return self.period_samples is not None or self.carrier_hz is not None

    @classmethod
    def from_manifest(cls, entry: dict) -> PeriodicSignal:
        """From one ``[[periodicSignals]]`` table (``name``, ``periodSamples`` or ``freqHz``, ``note``,
        ``carrierHz`` and ``windowMs``)."""
        def pair(key):
            v = entry.get(key)
            return None if v is None else (float(v[0]), float(v[1]))

        return cls(name=entry["name"], period_samples=entry.get("periodSamples"), freq_hz=pair("freqHz"),
                   note=entry.get("note", ""), carrier_hz=pair("carrierHz"), window_ms=pair("windowMs"))


@dataclasses.dataclass(frozen=True)
class PeriodicParams:
    block_s: float = 300.0
    min_spikes: int = 50
    max_spikes: int = 1000
    freq_step_hz: float = 0.0005
    control_ratio: float = 1.061
    threshold: float = 0.6
    seed: int = 0

    def to_dict(self) -> dict:
        return dataclasses.asdict(self)


def _clock_r(frames: np.ndarray, period: float) -> float:
    return float(np.abs(np.exp(2j * np.pi * (frames % period) / period).mean()))


def _best_r(t: np.ndarray, f_low: float, f_high: float, step: float) -> float:
    z = np.exp(2j * np.pi * f_low * t)
    w = np.exp(2j * np.pi * step * t)
    best = 0.0
    for _ in range(int(round((f_high - f_low) / step)) + 1):
        best = max(best, float(np.abs(z.mean())))
        z *= w
    return best


def unit_locks(frames: np.ndarray, fs: float, signals: list[PeriodicSignal],
               params: PeriodicParams | None = None, rng: np.random.Generator | None = None) -> dict:
    """One unit's locks: ``n_blocks``, and ``lock_<name>`` and ``control_<name>`` for each signal (NaN
    without a block of ``min_spikes``)."""
    params = params or PeriodicParams()
    rng = rng or np.random.default_rng(params.seed)
    frames = np.sort(np.asarray(frames, np.int64))
    block = int(round(params.block_s * fs))
    row = {"n_blocks": 0}
    vals = {s.name: ([], []) for s in signals}
    if frames.size:
        edges = np.searchsorted(frames, np.arange(0, frames[-1] + block, block))
        for a, b in zip(edges[:-1], edges[1:]):
            if b - a < params.min_spikes:
                continue
            sel = np.arange(a, b)
            if sel.size > params.max_spikes:
                sel = np.sort(rng.choice(sel, params.max_spikes, replace=False))
            f = frames[sel]
            t = f / fs
            row["n_blocks"] += 1
            for s in signals:
                lock, ctrl = vals[s.name]
                if s.period_samples is not None:
                    lock.append(_clock_r(f, float(s.period_samples)))
                    ctrl.append(_clock_r(f, s.period_samples * params.control_ratio))
                else:
                    lo, hi = s.freq_hz
                    lock.append(_best_r(t, lo, hi, params.freq_step_hz))
                    r = params.control_ratio
                    ctrl.append(_best_r(t, lo * r, hi * r, params.freq_step_hz * r))
    for s in signals:
        lock, ctrl = vals[s.name]
        row[f"lock_{s.name}"] = float(np.median(lock)) if lock else np.nan
        row[f"control_{s.name}"] = float(np.median(ctrl)) if ctrl else np.nan
    return row


def periodic_locks(sorting, signals: list[PeriodicSignal], params: PeriodicParams | None = None) -> pd.DataFrame:
    """Per unit of ``sorting`` (index ``unit_id``): ``num_spikes``, ``n_blocks``, ``lock_<name>`` and
    ``control_<name>`` for each signal, and ``is_periodic``."""
    params = params or PeriodicParams()
    rng = np.random.default_rng(params.seed)
    fs = sorting.get_sampling_frequency()
    rows = {}
    for u in sorting.unit_ids:
        frames = sorting.get_unit_spike_train(u)
        rows[u] = {"num_spikes": int(frames.size), **unit_locks(frames, fs, signals, params, rng)}
    df = pd.DataFrame.from_dict(rows, orient="index")
    df.index.name = "unit_id"
    df["is_periodic"] = periodic_flags(df, signals, params.threshold)
    return df


def periodic_flags(locks: pd.DataFrame, signals: list[PeriodicSignal], threshold: float) -> np.ndarray:
    """True where any ``lock_<name>`` is ``threshold`` or more."""
    cols = [f"lock_{s.name}" for s in signals]
    return (locks[cols].fillna(0.0).to_numpy() >= threshold).any(axis=1)


def write_locks(run_dir, locks: pd.DataFrame, signals: list[PeriodicSignal], params: PeriodicParams,
                **inputs) -> pathlib.Path:
    """``periodic_locks.csv`` and ``periodic_params.json`` (parameters, signals, inputs) in ``run_dir``."""
    run_dir = pathlib.Path(run_dir)
    out = run_dir / LOCKS_FILENAME
    locks.to_csv(out)
    (run_dir / PARAMS_FILENAME).write_text(json.dumps(
        {"params": params.to_dict(), "signals": [dataclasses.asdict(s) for s in signals],
         "inputs": {k: str(v) for k, v in inputs.items()}, "written": time.strftime("%Y-%m-%dT%H:%M:%S")},
        indent=2) + "\n")
    return out


def read_periodic_units(run_dir) -> list | None:
    """Unit ids flagged ``is_periodic`` in ``run_dir/periodic_locks.csv``, or None without the file."""
    path = pathlib.Path(run_dir) / LOCKS_FILENAME
    if not path.exists():
        return None
    df = pd.read_csv(path)
    return df.loc[df["is_periodic"].astype(bool), "unit_id"].tolist()


def unit_properties(locks: pd.DataFrame, signals: list[PeriodicSignal]) -> dict[str, np.ndarray]:
    """The sorting properties ``is_periodic`` and ``lock_<name>``, in ``locks``' unit order."""
    props = {"is_periodic": locks["is_periodic"].to_numpy(bool)}
    for s in signals:
        props[f"lock_{s.name}"] = locks[f"lock_{s.name}"].to_numpy(np.float64)
    return props
