"""Pulse efficacy in the first and last stimulation hour of a sleep deprivation (TTM-003-SD1), exploratory.

Events are the laser pulses and shams of ``results/sd_events_<session>.csv`` (``sd_events.py``). For each
stimulation window this reads the recording store in 60 s chunks and computes:

- multi-unit crossings as in ``docs/plans/2026-11-06_sd_first_last_hour_stimulation.md``: 300 to 6000 Hz,
  the median of the good channels subtracted, negative crossings of 5 MAD per wire (MAD per chunk), merged
  per tetrode within 1 ms;
- the LFP: the mean of each tetrode's wires decimated to 1 kHz, then 0.5 to 30 Hz over the whole window.

Per event: crossing counts per tetrode from -500 to 0 ms and in the windows of ``WINS``; the plan's OFF
period (a gap of 50 ms or more in a population's pooled crossings that spans onset + 20 ms) for TT5 alone
(the plan's suppressed-tetrode rule, which covers 10 to 20 ms for a 20 ms pulse) and for TT5 to TT9 and
TT11 (TTM-003-48H-2's suppressed tetrodes); the early (10 to 100 ms) and late (100 to 300 ms) LFP waves,
minus the mean from -200 to 0 ms; the synthetic EMG (per-window estimate) at onset and the mean log delta
power of the tetrodes over the 2 s before onset.

The responsive tetrodes R are those with 5 crossings/s or more before onset and, over both windows pooled,
a pulse-to-pre ratio of 0.8 or less from 10 to 20 ms. The suppression S of a set of events is the sum of
their crossings in a window over the sum expected from their pre-onset rates (1 = no change); the excess
suppression is S at shams minus S at pulses. Each window's measures get a moving-block bootstrap within
the window (blocks of 5 min of events, checked with 2 and 10 min), and last minus first is reported with
its 95 % interval.

Writes ``results/sd_efficacy_<E>.json``, ``results/sd_efficacy_<E>_events.csv`` (one row per event),
``results/sd_efficacy_<E>_tetrodes.csv`` (per tetrode and window) and figures in
``<experiment>/figures/sd_efficacy/``; the per-window crossings and LFP are cached in
``<experiment>/sd_efficacy/``.

Usage: python subjects/ttm-003/scripts/sd_efficacy.py --subject TTM-003 --experiment TTM-003-SD1
           [--workers 12] [--summary-only]
"""

from __future__ import annotations

import argparse
import json
import pathlib

import matplotlib
import numpy as np
import pandas as pd
import scipy.signal as sps
import spikeinterface as si
import xarray as xr
from joblib import Parallel, delayed

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from ttm import experiment as ep
from ttm.cli._common import add_experiment_args, experiment_from_args

SUBJECT_DIR = pathlib.Path(__file__).resolve().parents[1]
RESULTS = SUBJECT_DIR / "results"
FS = 30000
Q = 30
LFP_FS = FS // Q
CHUNK_S, PAD_S = 60.0, 1.0
THRESH_MAD, DEAD_MS = 5.0, 1.0
PRE_S, POST_S = 0.5, 0.95
WINS = {"10-20ms": (0.010, 0.020), "10-50ms": (0.010, 0.050), "20-100ms": (0.020, 0.100),
        "50-150ms": (0.050, 0.150)}
OFF_MIN_S, PROBE_S = 0.05, 0.02
EARLY, LATE, LFP_BASE = (0.010, 0.100), (0.100, 0.300), (-0.200, 0.0)
OFF_POPS = {"TT5": ["TT5"], "TT5-9,11": ["TT5", "TT6", "TT7", "TT8", "TT9", "TT11"]}
R_MIN_RATE, R_MAX_RATIO = 5.0, 0.8
BLOCK_MIN = (5, 2, 10)
N_BOOT = 2000
STATE_PRE_S = 2.0


def chunk(store: str, drop: list[str], a: int, n: int) -> tuple[dict, np.ndarray]:
    rec = si.read_zarr(store).remove_channels(drop) if drop else si.read_zarr(store)
    groups = np.asarray(rec.get_property("group")).astype(int)
    pad = int(PAD_S * FS)
    pa, pb = max(a - pad, 0), min(a + n + pad, rec.get_num_frames())
    x = rec.get_traces(start_frame=pa, end_frame=pb, return_in_uV=True).astype(np.float32)
    hf = sps.sosfiltfilt(sps.butter(3, [300, 6000], btype="bandpass", fs=FS, output="sos"), x, axis=0)
    ref = (hf - np.median(hf, axis=1, keepdims=True))[a - pa:a - pa + n].astype(np.float32)
    del hf
    mad = np.median(np.abs(ref), axis=0) / 0.6745
    dead = int(DEAD_MS * FS / 1000)
    spk = {}
    for g in np.unique(groups):
        idx = []
        for c in np.flatnonzero(groups == g):
            below = ref[:, c] < -THRESH_MAD * mad[c]
            idx.append(np.flatnonzero(below[1:] & ~below[:-1]) + 1)
        idx = np.sort(np.concatenate(idx))
        if idx.size:
            idx = idx[np.r_[True, np.diff(idx) > dead]]
        spk[int(g)] = (idx + a).astype(np.int64)
    del ref
    tet = np.stack([x[:, groups == g].mean(1) for g in np.unique(groups)], axis=1)
    dec = sps.decimate(tet, Q, ftype="fir", zero_phase=True, axis=0)
    off = (a - pa) // Q
    return spk, dec[off:off + n // Q].astype(np.float32)


def build_cache(exp, ev: pd.DataFrame, cache: pathlib.Path, workers: int) -> None:
    store = str(exp.store_path("blosc-zstd"))
    drop = list(exp.badChannels)
    rec = si.read_zarr(store).remove_channels(drop) if drop else si.read_zarr(store)
    groups = np.asarray(rec.get_property("group")).astype(int)
    tets = [f"TT{g + 1}" for g in np.unique(groups)]
    n = int(CHUNK_S * FS)
    for w, g in ev.groupby("window"):
        out = cache / f"window{w}.npz"
        if out.exists():
            continue
        a0 = int((g.onset_s.min() - 3.0) * FS) // Q * Q
        a1 = int((g.onset_s.max() + 3.0) * FS)
        starts = list(range(a0, a1, n))
        res = Parallel(n_jobs=workers)(delayed(chunk)(store, drop, a, n) for a in starts)
        spk = {k: np.concatenate([r[0][k] for r in res]) for k in res[0][0]}
        raw = np.concatenate([r[1] for r in res], axis=0)
        lfp = sps.sosfiltfilt(sps.butter(3, [0.5, 30], btype="bandpass", fs=LFP_FS, output="sos"), raw, axis=0)
        np.savez_compressed(out, a0=a0, tets=np.array(tets), lfp=lfp.astype(np.float32),
                            **{f"spk{k}": v for k, v in spk.items()})
        print(f"window {w}: {len(starts)} chunks, {sum(v.size for v in spk.values()):,} crossings -> {out}", flush=True)


def off_period(rel: np.ndarray) -> tuple[bool, float]:
    before, after = rel[rel <= PROBE_S], rel[rel > PROBE_S]
    start = before.max() if before.size else -PRE_S
    end = after.min() if after.size else POST_S
    return bool(end - start >= OFF_MIN_S), float(end)


def event_table(exp, ev: pd.DataFrame, cache: pathlib.Path) -> tuple[pd.DataFrame, np.ndarray, list[str], np.ndarray]:
    params = ep.load_experiment_params(exp.experiment_params_path)
    dep = ep.get_deprivation_period(params)
    emg = xr.open_zarr(exp.emg_path)["per_window"].load()
    delta = xr.open_zarr(exp.idelta_path)["pwr"].load()
    log_delta = np.log(delta.clip(min=1e-12)).mean("tetrode")
    rows, counts, lfps = [], [], []
    for w, g in ev.groupby("window"):
        z = np.load(cache / f"window{w}.npz")
        tets = [str(t) for t in z["tets"]]
        a0, lfp = int(z["a0"]), z["lfp"]
        spk = [z[f"spk{int(t[2:]) - 1}"] / FS for t in tets]
        for e in g.to_dict("records"):
            t = e["onset_s"]
            rel = [s[np.searchsorted(s, t - PRE_S):np.searchsorted(s, t + POST_S)] - t for s in spk]
            c = np.array([[((r >= -PRE_S) & (r < 0)).sum()] + [((r >= lo) & (r < hi)).sum() for lo, hi in WINS.values()]
                          for r in rel])
            counts.append(c)
            i0 = int(round((t * FS - a0) / Q))
            seg = lfp[i0 - int(PRE_S * LFP_FS):i0 + int(POST_S * LFP_FS)]
            lfps.append(seg)
            row = {"window": w, "index": e["index"], "type": e["type"], "onset_s": t,
                   "sd_h": (t - dep[0]) / 3600 if dep else np.nan,
                   "emg": float(emg.sel(time=t, method="nearest")),
                   "log_delta_pre": float(log_delta.sel(time=slice(t - STATE_PRE_S, t)).mean())}
            for name, pop in OFF_POPS.items():
                pooled = np.sort(np.concatenate([rel[tets.index(p)] for p in pop]))
                row[f"off_{name}"], row[f"off_end_{name}"] = off_period(pooled)
            rows.append(row)
    return pd.DataFrame(rows), np.stack(counts), tets, np.stack(lfps)


def responsive(df, counts, tets) -> tuple[list[int], pd.DataFrame]:
    pre_rate = counts[:, :, 0].sum(0) / (len(df) * PRE_S)
    lo, hi = WINS["10-20ms"]
    rows = []
    for j, t in enumerate(tets):
        r = {"tetrode": t, "pre_rate": pre_rate[j]}
        for w in (0, 1, 2):
            for typ in ("pulse", "sham"):
                m = (df.type == typ).to_numpy() & ((df.window == w).to_numpy() if w else True)
                for k, (name, (a, b)) in enumerate(WINS.items()):
                    r[f"S_{typ}_{name}_w{w or 'both'}"] = counts[m, j, k + 1].sum() / (counts[m, j, 0].sum() * (b - a) / PRE_S)
        rows.append(r)
    tab = pd.DataFrame(rows)
    R = [j for j in range(len(tets)) if tab.pre_rate[j] >= R_MIN_RATE and tab["S_pulse_10-20ms_wboth"][j] <= R_MAX_RATIO]
    return R, tab


def hour_measures(d: pd.DataFrame, c: np.ndarray, lw: dict, R: list[int]) -> dict:
    out = {}
    for typ in ("pulse", "sham"):
        m = (d.type == typ).to_numpy()
        for k, (name, (a, b)) in enumerate(WINS.items()):
            exp_ = c[m][:, R, 0].sum() * (b - a) / PRE_S
            out[f"S_{typ}_{name}"] = c[m][:, R, k + 1].sum() / exp_
            exp5 = c[m][:, [lw["TT5"]], 0].sum() * (b - a) / PRE_S
            out[f"S5_{typ}_{name}"] = c[m][:, [lw["TT5"]], k + 1].sum() / exp5
        for name in OFF_POPS:
            out[f"off_{typ}_{name}"] = d[f"off_{name}"].to_numpy()[m].mean()
        out[f"early_{typ}"] = d["early"].to_numpy()[m].mean()
        out[f"late_{typ}"] = d["late"].to_numpy()[m].mean()
    for name in WINS:
        out[f"excess_{name}"] = out[f"S_sham_{name}"] - out[f"S_pulse_{name}"]
        out[f"excess5_{name}"] = out[f"S5_sham_{name}"] - out[f"S5_pulse_{name}"]
    for name in OFF_POPS:
        out[f"off_excess_{name}"] = out[f"off_pulse_{name}"] - out[f"off_sham_{name}"]
    out["early_excess"] = out["early_pulse"] - out["early_sham"]
    out["late_excess"] = out["late_pulse"] - out["late_sham"]
    return out


def block_boot(d: pd.DataFrame, c: np.ndarray, lw, R, block_min: float, rng) -> list[dict]:
    n = len(d)
    L = max(1, int(round(n * block_min * 60 / (d.onset_s.max() - d.onset_s.min()))))
    starts = np.arange(n - L + 1)
    reps = []
    for _ in range(N_BOOT):
        idx = np.concatenate([np.arange(s, s + L) for s in rng.choice(starts, int(np.ceil(n / L)))])[:n]
        reps.append(hour_measures(d.iloc[idx].reset_index(drop=True), c[idx], lw, R))
    return reps


def summarize(exp, ev: pd.DataFrame, cache: pathlib.Path, figdir: pathlib.Path) -> None:
    df, counts, tets, lfps = event_table(exp, ev, cache)
    R, tab = responsive(df, counts, tets)
    lw = {t: j for j, t in enumerate(tets)}
    lt = (np.arange(lfps.shape[1]) / LFP_FS) - PRE_S
    base = lfps[:, (lt >= LFP_BASE[0]) & (lt < LFP_BASE[1])].mean(1)
    for name, (a, b) in (("early", EARLY), ("late", LATE)):
        df[name] = (lfps[:, (lt >= a) & (lt < b)].mean(1) - base)[:, R].mean(1)
    for k, name in enumerate(WINS):
        df[f"n_R_{name}"] = counts[:, R, k + 1].sum(1)
    df["n_R_pre"] = counts[:, R, 0].sum(1)
    E = f"{exp.experiment}"
    df.to_csv(RESULTS / f"sd_efficacy_{E}_events.csv", index=False)
    tab.to_csv(RESULTS / f"sd_efficacy_{E}_tetrodes.csv", index=False)

    rng = np.random.default_rng(20261111)
    hours = {w: (df[df.window == w].reset_index(drop=True), counts[(df.window == w).to_numpy()]) for w in (1, 2)}
    point = {w: hour_measures(*hours[w], lw, R) for w in (1, 2)}
    summary = {"experiment": E, "responsive": [tets[j] for j in R],
               "n_events": {f"w{w}_{t}": int(((df.window == w) & (df.type == t)).sum()) for w in (1, 2) for t in ("pulse", "sham")},
               "sd_h": {f"w{w}": [round(float(hours[w][0].sd_h.min()), 3), round(float(hours[w][0].sd_h.max()), 3)] for w in (1, 2)},
               "hour": {f"w{w}": {k: float(v) for k, v in point[w].items()} for w in (1, 2)}, "diff": {}}
    for bm in BLOCK_MIN:
        b1, b2 = (block_boot(*hours[w], lw, R, bm, rng) for w in (1, 2))
        for k in point[1]:
            dd = np.array([y[k] - x[k] for x, y in zip(b1, b2)])
            e = summary["diff"].setdefault(k, {"last_minus_first": float(point[2][k] - point[1][k])})
            e[f"ci95_{bm}min"] = [float(np.nanpercentile(dd, 2.5)), float(np.nanpercentile(dd, 97.5))]
            e[f"se_{bm}min"] = float(np.nanstd(dd))
            for w, b in ((1, b1), (2, b2)):
                summary["hour"][f"w{w}"].setdefault(f"{k}_se_{bm}min", float(np.nanstd([x[k] for x in b])))
    st = df.groupby(["window"]).agg(emg_median=("emg", "median"), emg_q25=("emg", lambda x: x.quantile(0.25)),
                                    emg_q75=("emg", lambda x: x.quantile(0.75)), log_delta_median=("log_delta_pre", "median"))
    summary["state"] = {f"w{w}": {k: float(v) for k, v in r.items()} for w, r in st.iterrows()}
    terc = pd.qcut(df.log_delta_pre, 3, labels=["low", "mid", "high"])
    by_state = {}
    for lab in ("low", "mid", "high"):
        for w in (1, 2):
            m = ((terc == lab) & (df.window == w)).to_numpy()
            d, c = df[m].reset_index(drop=True), counts[m]
            hm = hour_measures(d, c, lw, R)
            by_state[f"{lab}_w{w}"] = {"n": int(m.sum()), "excess_10-20ms": float(hm["excess_10-20ms"]),
                                       "late_excess": float(hm["late_excess"])}
    summary["by_delta_tercile"] = by_state
    (RESULTS / f"sd_efficacy_{E}.json").write_text(json.dumps(summary, indent=1) + "\n")

    figdir.mkdir(parents=True, exist_ok=True)
    fig, axs = plt.subplots(1, 2, figsize=(12, 4))
    edges = np.arange(-0.2, 0.3005, 0.002)
    for w, ls in ((1, "-"), (2, "--")):
        z = np.load(cache / f"window{w}.npz")
        sp = np.sort(np.concatenate([z[f"spk{int(tets[j][2:]) - 1}"] for j in R])) / FS
        for typ, col in (("pulse", "C3"), ("sham", "C0")):
            on = df[(df.window == w) & (df.type == typ)].onset_s.to_numpy()
            h = np.zeros(edges.size - 1)
            for t in on:
                seg = sp[np.searchsorted(sp, t + edges[0]):np.searchsorted(sp, t + edges[-1])] - t
                h += np.histogram(seg, edges)[0]
            axs[0].plot(edges[:-1] * 1000, h / on.size / 0.002, ls=ls, color=col, lw=1, label=f"window {w} {typ}")
            m = ((df.window == w) & (df.type == typ)).to_numpy()
            axs[1].plot(lt * 1000, (lfps[m][:, :, R].mean(2) - base[m][:, R].mean(1)[:, None]).mean(0), ls=ls,
                        color=col, lw=1, label=f"window {w} {typ}")
    axs[0].set(xlabel="ms from onset", ylabel="crossings/s, responsive tetrodes pooled",
               title=f"multi-unit ({', '.join(tets[j] for j in R)})")
    axs[1].set(xlabel="ms from onset", ylabel="LFP 0.5-30 Hz (uV), minus -200..0 ms", xlim=(-200, 600), title="LFP")
    for ax in axs:
        ax.axvspan(0, 20, color="gold", alpha=0.3, lw=0)
        ax.legend(fontsize=7)
    fig.tight_layout()
    fig.savefig(figdir / "psth_lfp_by_window.png", dpi=120)
    plt.close(fig)

    fig, axs = plt.subplots(1, 2, figsize=(12, 4))
    for w in (1, 2):
        d, c = hours[w]
        b = ((d.onset_s - d.onset_s.min()) // 600).astype(int).to_numpy()
        xs, ys, s5 = [], [], []
        for k in np.unique(b):
            m = b == k
            hm = hour_measures(d[m].reset_index(drop=True), c[m], lw, R)
            xs.append(float(d.sd_h[m].mean()))
            ys.append(hm["excess_10-20ms"])
            s5.append(hm["late_excess"])
        axs[0].plot(xs, ys, "o-", label=f"window {w}")
        axs[1].plot(xs, s5, "o-", label=f"window {w}")
    axs[0].set(xlabel="hours into the sleep deprivation", ylabel="excess suppression 10-20 ms (sham S - pulse S)",
               title="per 10 min")
    axs[1].set(xlabel="hours into the sleep deprivation", ylabel="late LFP wave, pulse - sham (uV)", title="per 10 min")
    for ax in axs:
        ax.legend(fontsize=8)
    fig.tight_layout()
    fig.savefig(figdir / "time_course.png", dpi=120)
    plt.close(fig)
    print(json.dumps({k: summary[k] for k in ("responsive", "n_events", "sd_h", "state")}, indent=1))


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    add_experiment_args(ap)
    ap.add_argument("--workers", type=int, default=12)
    ap.add_argument("--summary-only", action="store_true")
    a = ap.parse_args()
    exp = experiment_from_args(a)
    ev = pd.read_csv(RESULTS / f"sd_events_{exp.session}.csv")
    cache = exp.experiment_dir / "sd_efficacy"
    cache.mkdir(parents=True, exist_ok=True)
    if not a.summary_only:
        build_cache(exp, ev, cache, a.workers)
    summarize(exp, ev, cache, exp.figures_dir / "sd_efficacy")


if __name__ == "__main__":
    main()
