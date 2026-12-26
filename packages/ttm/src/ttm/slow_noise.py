"""Factors that take the carry's window noise to a slow noise level, from the seed templates.

The carry measures each unit's noise in every window (``ttm.carry.window_noise``), so its admission
floor follows the noise of the state the animal is in. The table made here holds, per window and
tetrode, the factor ``ttm.carry.run_carry`` (``noise_scale``) puts on that noise to hold the floor at a
level that changes over hours:

- ``noise_trace`` measures the same noise term (``ttm.carry.mf_noise``) of every template of the
  starting bank on a ``piece_s`` piece every ``step_s``, and on the carry's own blocks per window.
- ``noise_scale_table`` splits each tetrode's log noise into a constant per unit and a course its units
  share (median polish), over the pieces clear of its bad periods. The slow level at a window is the
  ``quantile`` of the course over the pieces within ``half_width_h`` of the window's centre, plus one
  constant per tetrode (``lift``, the median of the course minus that quantile over the recording),
  so that it sits at the typical noise. The factor is the median over units of the slow level over
  the window's noise.

It reads no hypnogram, and takes the quantile as the noise of quiet sleep: the span has to hold
enough of it. ``table_warnings`` names what can be seen of that from the table.
"""

from __future__ import annotations

import dataclasses
import json
import pathlib
import time

import numpy as np
import pandas as pd

from ttm import capture as cp
from ttm import carry as cr

TABLE_FILENAME = "noise_scale.csv"
PARAMS_FILENAME = "noise_scale_params.json"
TRACE_FILENAME = "noise_scale_trace.npz"


@dataclasses.dataclass(frozen=True, kw_only=True)
class SlowNoiseParams:
    """``shared_range_warn`` is the range over the windows, in natural log, of the slow level the
    tetrodes share above which ``table_warnings`` warns. It is 0.08 on TTM-003-48H and TTM-003-48H-2.
    With the sleep of part of them left out, it is 0.13 to 0.19 for gaps of about 11 h or more that
    start 6 h or later, and under 0.12 for the first 12 h, the whole recording and most gaps of 6 to
    10 h (``investigations/slow-noise-bar/sleepless_span.py``)."""

    piece_s: float = 2.0
    step_s: float = 10.0
    half_width_h: float = 6.0
    quantile: float = 0.1
    shared_range_warn: float = 0.12

    def to_dict(self) -> dict:
        return dataclasses.asdict(self)


def _trace_window(binary, W, drop, bank: cr.Bank, w: int, carry_params: cr.CarryParams, params: SlowNoiseParams):
    rec = cr.whitened_recording(cr.open_sorting_recording(binary, drop), W)
    fs = rec.get_sampling_frequency()
    win = int(carry_params.window_s * fs)
    a, b = w * win, min((w + 1) * win, rec.get_num_frames())
    piece, step = int(params.piece_s * fs), int(params.step_s * fs)
    frames = np.arange(a, b - piece + 1, step, dtype=np.int64)
    sigma, window = np.empty((frames.size, len(bank.ids))), np.empty(len(bank.ids))
    tetrodes = []
    for g in np.unique(bank.group).tolist():
        m, idx = bank.group == g, cp.tetrode_channel_indices(rec, g)
        tetrodes.append((m, idx, bank.T[m][:, :, :len(idx)]))
        window[m] = cr.window_noise(rec, g, a, b, tetrodes[-1][2], carry_params)
    for i, s in enumerate(frames.tolist()):
        x = rec.get_traces(start_frame=s, end_frame=s + piece).astype(np.float32)
        for m, idx, T in tetrodes:
            sigma[i, m] = cr.mf_noise(x[:, idx], T)
    return frames, sigma, window


def noise_trace(binary, W: np.ndarray, bank: cr.Bank, *, carry_params: cr.CarryParams = cr.CarryParams(),
                params: SlowNoiseParams = SlowNoiseParams(), drop_channel_ids=(), n_jobs: int = 16) -> dict:
    """The noise of ``bank``'s whitened templates over the binary at ``binary`` whitened with ``W``:
    ``frames`` (each piece's first), ``sigma`` (pieces, units), ``sigma_window`` (windows, units; the
    noise a carry of these templates measures) and the units' ``ids`` and ``group``. Units on a
    tetrode with no channel left are not measured."""
    from joblib import Parallel, delayed, parallel_config

    drop = list(drop_channel_ids)
    rec = cr.open_sorting_recording(binary, drop)
    n_windows = int(np.ceil(rec.get_num_frames() / int(carry_params.window_s * rec.get_sampling_frequency())))
    bank = bank.select_groups(np.unique(np.asarray(rec.get_property("group")).astype(int)))
    with parallel_config(backend="loky", inner_max_num_threads=1):
        res = Parallel(n_jobs=n_jobs)(
            delayed(_trace_window)(binary, W, drop, bank, w, carry_params, params) for w in range(n_windows))
    return {"ids": bank.ids, "group": bank.group, "frames": np.concatenate([r[0] for r in res]),
            "sigma": np.concatenate([r[1] for r in res]), "sigma_window": np.stack([r[2] for r in res])}


def median_polish(L: np.ndarray, n_iter: int = 20) -> tuple[np.ndarray, np.ndarray]:
    """``a`` per column and ``f`` per row with ``L`` near ``a + f``, the median of ``a`` moved to ``f``."""
    a = np.median(L, axis=0)
    for _ in range(n_iter):
        f = np.median(L - a, axis=1)
        a = np.median(L - f[:, None], axis=0)
    c = np.median(a)
    return a - c, f + c


def _clear(starts: np.ndarray, length: int, periods) -> np.ndarray:
    """Which of the pieces [start, start + ``length``) overlap none of ``periods`` (sorted, disjoint)."""
    if not len(periods):
        return np.ones(starts.size, bool)
    s, e = np.array(periods, np.int64).T
    i = np.searchsorted(e, starts, side="right")
    return ~((i < s.size) & (s[np.minimum(i, s.size - 1)] < starts + length))


def noise_scale_table(trace: dict, groups, *, fs: float, bad_periods: dict | None = None,
                      carry_params: cr.CarryParams = cr.CarryParams(),
                      params: SlowNoiseParams = SlowNoiseParams()) -> pd.DataFrame:
    """One row per window and tetrode of ``groups``, from ``noise_trace``'s ``trace`` and the bad periods
    in absolute frames: ``scale`` (the factor), ``p10`` and ``p90`` (over the tetrode's units),
    ``n_units``, ``pieces`` (those the slow level is read from), ``log_level`` (the slow level, natural
    log, for the tetrode's median unit), ``lift`` and ``filled``. A tetrode without a unit in the bank, or bad
    throughout a window's span, takes the median factor of the window's other tetrodes (``filled`` 1)."""
    frames, n_windows = trace["frames"], trace["sigma_window"].shape[0]
    win, piece = int(carry_params.window_s * fs), int(params.piece_s * fs)
    centres = (np.arange(n_windows) + 0.5) * win
    half = params.half_width_h * 3600 * fs
    tables = []
    for g in sorted(int(g) for g in groups):
        t = pd.DataFrame({"window": np.arange(n_windows), "group": g, "n_units": 0, "scale": np.nan, "p10": np.nan,
                          "p90": np.nan, "pieces": 0, "log_level": np.nan, "lift": np.nan})
        tables.append(t)
        m = trace["group"] == g
        if not m.any():
            continue
        t["n_units"] = int(m.sum())
        ok = _clear(frames, piece, (bad_periods or {}).get(g, [])) & (trace["sigma"][:, m] > 0).all(axis=1)
        if not ok.any():
            continue
        at = frames[ok]
        a, f = median_polish(np.log(trace["sigma"][ok][:, m]))
        near = [f[np.abs(at - c) <= half] for c in centres]
        low = np.array([np.quantile(v, params.quantile) if v.size else np.nan for v in near])
        lift = np.median(f - low[at // win])
        with np.errstate(divide="ignore"):
            r = np.exp(a + (low + lift)[:, None]) / trace["sigma_window"][:, m]
        r[~np.isfinite(r).all(axis=1)] = np.nan
        t["scale"], t["p10"], t["p90"] = np.median(r, axis=1), *np.quantile(r, [0.1, 0.9], axis=1)
        t["pieces"], t["log_level"], t["lift"] = [v.size for v in near], low + lift, lift
    out = pd.concat(tables).sort_values(["window", "group"], ignore_index=True)
    out["filled"] = out["scale"].isna().astype(int)
    out["scale"] = out["scale"].fillna(out.groupby("window")["scale"].transform("median"))
    if out["scale"].isna().any():
        raise ValueError(f"no tetrode has a slow noise level in windows {out.window[out.scale.isna()].unique().tolist()}")
    return out


def shared_range(table: pd.DataFrame) -> float:
    """The range over the windows of the slow level the tetrodes share: the median over tetrodes of
    ``log_level`` minus the tetrode's median."""
    level = table.pivot(index="window", columns="group", values="log_level").dropna(axis=1, how="all")
    shared = (level - level.median()).median(axis=1)
    return float(shared.max() - shared.min())


def table_warnings(table: pd.DataFrame, n_frames: int, fs: float,
                   params: SlowNoiseParams = SlowNoiseParams()) -> list[str]:
    """What the table shows of a recording its rule does not suit: one shorter than a full span, a slow
    level that moves on all tetrodes together (a span without enough sleep raises it), and tetrodes with
    factors from the others. A recording with too little sleep throughout shows none of these."""
    out = []
    hours, span = n_frames / fs / 3600, 2 * params.half_width_h
    if hours < span:
        out.append(f"the recording's {hours:.1f} h are shorter than the {span:g} h span of the slow noise level; "
                   f"it follows the states in them")
    if (r := shared_range(table)) > params.shared_range_warn:
        out.append(f"the slow noise level moves by {100 * np.expm1(r):.0f} % on all tetrodes together (over "
                   f"{100 * np.expm1(params.shared_range_warn):.0f} %); a {span:g} h span without enough sleep does this")
    filled = table[table["filled"] == 1]
    if len(filled):
        n = filled.groupby("group").size()
        out.append("factors taken from the other tetrodes' median: "
                   + ", ".join(f"group {g} in {k} windows" for g, k in n.items()))
    return out


def make_noise_scale(run_dir: pathlib.Path, binary, W: np.ndarray, bank: cr.Bank, *, bad_periods: dict | None = None,
                     carry_params: cr.CarryParams = cr.CarryParams(), params: SlowNoiseParams = SlowNoiseParams(),
                     drop_channel_ids=(), n_jobs: int = 16, inputs: dict | None = None) -> pathlib.Path:
    """``noise_scale.csv`` in ``run_dir`` from ``bank``'s whitened templates, with the trace it was read from
    (``noise_scale_trace.npz``) and its parameters, ``inputs`` and warnings (``noise_scale_params.json``).
    A table already there is kept if it was made with the same parameters, and refused otherwise."""
    run_dir = pathlib.Path(run_dir)
    out, record = run_dir / TABLE_FILENAME, run_dir / PARAMS_FILENAME
    want = {**params.to_dict(), **{k: getattr(carry_params, k) for k in ("window_s", "noise_block_s", "noise_n_blocks")}}
    if out.exists():
        info = json.loads(record.read_text()) if record.exists() else {}
        if info.get("params") != want:
            raise ValueError(f"{out} was made another way; use another run directory")
        cr.log(f"noise scale exists: {out}")
        for msg in info["warnings"]:
            cr.log(f"WARNING {msg}")
        return out
    t0 = time.time()
    rec = cr.open_sorting_recording(binary, drop_channel_ids)
    fs = rec.get_sampling_frequency()
    trace = noise_trace(binary, W, bank, carry_params=carry_params, params=params, drop_channel_ids=drop_channel_ids,
                        n_jobs=n_jobs)
    np.savez(run_dir / TRACE_FILENAME, **trace)
    table = noise_scale_table(trace, np.unique(np.asarray(rec.get_property("group")).astype(int)), fs=fs,
                              bad_periods=bad_periods, carry_params=carry_params, params=params)
    warnings = table_warnings(table, rec.get_num_frames(), fs, params)
    record.write_text(json.dumps({"params": want, "inputs": {k: str(v) for k, v in (inputs or {}).items()},
                                  "shared_range": shared_range(table), "warnings": warnings,
                                  "versions": cr.package_versions(("ttm", "spikeinterface", "numpy")),
                                  "written": time.strftime("%Y-%m-%dT%H:%M:%S")}, indent=2) + "\n")
    table.to_csv(out, index=False, float_format="%.5f")
    q = table["scale"].quantile([0.1, 0.5, 0.9]).tolist()
    cr.log(f"noise scale in {(time.time() - t0) / 60:.1f} min -> {out}; factors {q[1]:.2f} (10th to 90th percentile "
           f"{q[0]:.2f} to {q[2]:.2f})")
    for msg in warnings:
        cr.log(f"WARNING {msg}")
    return out
