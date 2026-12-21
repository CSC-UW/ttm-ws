"""circus-omp's fits and the carry's admission on pieces of a run's whitened traces and on two
surrogates without spikes, at the run's noise bar ("main") and at that bar times a ttm-sort
--noise-scale table ("table").

For each piece of PIECES (window, offset_s) and each tetrode: the units the run matched in that window
(bankin_wNN.npz, matched), its templates and, per bar, each unit's sigma (the run's, or the run's times
the tetrode's factor). circus-omp runs as the carry runs it (gated selection, amplitude bounds from the
bar's sigma); spike_scores and admit follow, without pulses or bad periods, which the pieces avoid.
Traces: "native"; "negated", the traces times -1; "phase", every frequency given one random phase shift
on all channels, which keeps the auto- and cross-spectra and breaks the spikes' shapes (as
negated_fits.py in investigations/pipeline-reevaluation).

The relative floor's reference (each unit's median amplitude of lead spikes) is taken from the run's
saved fits of the whole window under each bar, as the carry would have it, not from the piece's own
fits: admit gets the amplitudes divided by that reference and a rel_min_lead it cannot reach, which
leaves its reference at 1. --check first replays every given window's saved fits this way at the run's
bar and counts the reasons that differ from the saved ones.

Usage: surrogate_fits.py RUN SCALE_CSV PIECES.csv OUT.csv [--tetrodes 4 ... 12] [--seconds 60]
    [--seed 0] [--jobs 9] [--check] [--traces native negated phase] [--times TIMES.npz]
OUT.csv: per piece, tetrode, unit, trace and bar: fits and fits by reason, the bar's sigma, the
unit's sigma on the native piece itself (sigma_piece, mf_noise over its SECONDS, spikes included, as
window_noise measures a window), the same on this trace (sigma_trace) with the projection's standard
deviation (sd_trace), and the unit's amplitude reference.
TIMES.npz (--times): every accepted fit's window, tetrode, trace, bar, unit and frame in the store.
"""
import argparse
import ast
import dataclasses
import json
import pathlib

import numpy as np
import pandas as pd
from joblib import Parallel, delayed
from spikeinterface.core import NumpyRecording
from spikeinterface.core.node_pipeline import run_node_pipeline
from ttm import capture as cp
from ttm import carry as cr
from ttm.matching import PerGroupMatching

REASONS = {0: "accepted", 1: "floor", 2: "shape", 3: "refractory", 5: "bad_period"}


def phase_surrogate(x, rng):
    X = np.fft.rfft(x.astype(np.float64), axis=0)
    ph = np.exp(1j * rng.uniform(0.0, 2 * np.pi, X.shape[0]))
    ph[0] = 1.0
    if x.shape[0] % 2 == 0:
        ph[-1] = 1.0
    return np.fft.irfft(X * ph[:, None], n=x.shape[0], axis=0).astype(np.float32)


def projection_spread(x, T):
    """Per template, the MAD / 0.6745 and the standard deviation of the projection of ``x`` on the
    unit-norm template (``mf_noise`` and its non-robust counterpart)."""
    from scipy.signal import oaconvolve

    seg = x.astype(np.float64)
    mad, sd = np.zeros(len(T)), np.zeros(len(T))
    for k, t in enumerate(T):
        th = t / max(np.linalg.norm(t), 1e-12)
        y = sum(oaconvolve(seg[:, c], th[::-1, c], mode="valid") for c in range(seg.shape[1]))
        mad[k] = np.median(np.abs(y - np.median(y))) / 0.6745
        sd[k] = y.std()
    return mad, sd


def setup(run):
    cfg = json.loads((run / "carry_params.json").read_text())
    params = cr.CarryParams(**{k: v for k, v in cfg["params"].items() if k in cr.CarryParams.__dataclass_fields__})
    inp = cfg["inputs"]
    drop = ast.literal_eval(inp["dropped_channels"]) if inp.get("dropped_channels") else []
    return params, inp, drop


def amp_refs(z, bankin, sigma_bar, params, *, fs, a, pulses, bad):
    """Per bankin unit, the relative floor's reference admit computes from the window's fits ``z``
    with each fit's snr rescaled to ``sigma_bar``."""
    k_of = {int(u): k for k, u in enumerate(bankin["ids"])}
    k = np.array([k_of[int(u)] for u in z["unit"]], np.int64)
    snr = z["snr"] * bankin["sigma"][k] / sigma_bar[k]
    in_bad = np.zeros(k.size, bool)
    for g in np.unique(bankin["group"]):
        m = bankin["group"][k] == g
        if bad.get(int(g)):
            st, en = np.array(bad[int(g)]).T
            in_bad[m] = cr.in_intervals(z["frame"][m], st, en)
    ok = (snr >= params.snr_floor) & ~in_bad & (z["cos_pl"] >= params.cos_floor)
    post = int(params.pulse_exclude_post_ms * 1e-3 * fs)
    outside = ~cr.in_intervals(z["frame"], pulses[0], pulses[1] + post) if pulses is not None else np.ones(k.size, bool)
    lead_frames = int(params.lead_ms * 1e-3 * fs)
    ref = np.ones(len(bankin["ids"]))
    for j in range(len(ref)):
        idx = np.flatnonzero((k == j) & ok)
        if idx.size < params.rel_min_lead:
            continue
        idx = idx[np.argsort(z["frame"][idx] - a, kind="stable")]
        lead = np.r_[True, np.diff(z["frame"][idx]) > lead_frames] & outside[idx]
        if lead.sum() >= params.rel_min_lead:
            ref[j] = float(np.median(z["a"][idx[lead]]))
    return ref


def check(z, bankin, ref, params, *, fs, a, n_frames, pulses, bad):
    """Reasons that differ between the saved ones and admit with amplitudes over ``ref``."""
    p = dataclasses.replace(params, rel_min_lead=10 ** 12)
    zz = dict(z)
    k_of = {int(u): k for k, u in enumerate(bankin["ids"])}
    zz["a"] = z["a"] / ref[np.array([k_of[int(u)] for u in z["unit"]], np.int64)]
    bank = cr.Bank(bankin["ids"], bankin["group"], bankin["T"])
    r, _ = cr.readmit_window(zz, bank, p, fs=fs, a=a, n_frames=n_frames, pulses=pulses, bad_periods=bad)
    return int((r != z["reason"]).sum())


def one(run, w, off, tt, sigmas, refs, seconds, seed, traces=("native", "negated", "phase"), times=False):
    params, inp, drop = setup(run)
    _, rec = cr._open(inp["binary"], np.load(inp["whitening"])["W"], drop)
    fs = rec.get_sampling_frequency()
    a = w * int(params.window_s * fs) + int(round(off * fs))
    b = a + int(seconds * fs)
    zb = np.load(run / "carry" / f"bankin_w{w:02d}.npz")
    keep = (zb["group"] == tt - 1) & zb["matched"]
    if not keep.any():
        return []
    bank = cr.Bank(zb["ids"][keep], zb["group"][keep], zb["T"][keep])
    nch = int((np.asarray(rec.get_property("group")).astype(int) == tt - 1).sum())
    T = bank.T[:, :, :nch]
    x0 = cp.load_tetrode_traces(rec, tt - 1, a, b)
    noise, _ = cp.noise_mad_excised(x0)
    ids = np.asarray(rec.channel_ids)[cp.tetrode_channel_indices(rec, tt - 1)]
    rng = np.random.default_rng([seed, w, tt])
    p = dataclasses.replace(params, rel_min_lead=10 ** 12)
    rows, kept = [], []
    versions = {"native": lambda: x0, "negated": lambda: -x0, "phase": lambda: phase_surrogate(x0, rng)}
    for trace in ("native", "negated", "phase"):
        if trace not in traces:
            continue
        x = versions[trace]()
        sigma_trace, sd_trace = projection_spread(x, T)
        if trace == "native":
            sigma_piece = sigma_trace
        win = NumpyRecording([x], sampling_frequency=fs, channel_ids=ids)
        win.set_channel_locations(rec.get_channel_locations(channel_ids=ids))
        win.set_property("group", np.full(ids.size, tt - 1))
        for bar in sigmas:
            sigma, ref = sigmas[bar][keep], refs[bar][keep]
            bounds = cr.amplitude_bounds(bank, sigma, params)
            node = PerGroupMatching(win, bank.templates(win, params.nbefore), method=params.method,
                                    amplitudes=bounds, select_within_bounds=params.gated_selection)
            sp = run_node_pipeline(win, [node], {"n_jobs": 1, "chunk_duration": "1s", "progress_bar": False},
                                   job_name="match", squeeze_output=True, names=["spikes"])
            node.clean()
            o = np.argsort(sp["sample_index"], kind="stable")
            fl = sp["sample_index"][o].astype(np.int64)
            lab = sp["cluster_index"][o].astype(np.int64)
            amp = cr.guard_amplitudes(sp["amplitude"][o].astype(np.float64), params)
            sc = cr.spike_scores(x, fl, lab, amp, T, noise, sigma, params.nbefore, params.nafter)
            reason, _ = cr.admit(fl + a, lab, amp / ref[lab], sc["snr"], sc["cos_pl"], len(T), p, fs=fs, a=a,
                                 n_frames=x.shape[0])
            for j, uid in enumerate(bank.ids):
                m = lab == j
                rows.append(dict(window=w, offset_s=off, tetrode=tt, unit=int(uid), trace=trace, bar=bar,
                                 seconds=seconds, sigma=float(sigma[j]),
                                 sigma_piece=float(sigma_piece[j]), sigma_trace=float(sigma_trace[j]),
                                 sd_trace=float(sd_trace[j]), amp_ref=float(ref[j]), fits=int(m.sum()),
                                 **{name: int(np.sum(m & (reason == r))) for r, name in REASONS.items()}))
            acc = reason == 0
            kept.append(dict(window=w, tetrode=tt, trace=trace, bar=bar, unit=bank.ids[lab[acc]],
                             frame=fl[acc] + a))
    return (rows, kept) if times else rows


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("run", type=pathlib.Path)
    ap.add_argument("scale")
    ap.add_argument("pieces")
    ap.add_argument("out")
    ap.add_argument("--tetrodes", type=int, nargs="+", default=list(range(4, 13)))
    ap.add_argument("--seconds", type=float, default=60.0)
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--jobs", type=int, default=9)
    ap.add_argument("--check", action="store_true")
    ap.add_argument("--traces", nargs="+", default=["native", "negated", "phase"])
    ap.add_argument("--times")
    args = ap.parse_args()
    params, inp, drop = setup(args.run)
    rec = cr.open_sorting_recording(inp["binary"], drop)
    fs, n_total = rec.get_sampling_frequency(), rec.get_num_frames()
    wf = int(params.window_s * fs)
    pulses = cr.read_pulses(inp["pulses"], fs) if inp["pulses"] != "None" else None
    bad = cr.read_bad_periods(inp["bad_periods"], fs) if inp["bad_periods"] != "None" else {}
    scale = cr.read_noise_scale(args.scale)
    pieces = pd.read_csv(args.pieces)
    jobs = []
    for pc in pieces.itertuples():
        w = int(pc.window)
        zb = dict(np.load(args.run / "carry" / f"bankin_w{w:02d}.npz"))
        z = dict(np.load(args.run / "carry" / f"spikes_w{w:02d}.npz"))
        sigmas = {"main": zb["sigma"], "table": zb["sigma"] * np.array([scale[(w, int(g))] for g in zb["group"]])}
        kw = dict(fs=fs, a=w * wf, pulses=pulses, bad=bad)
        refs = {bar: amp_refs(z, zb, s, params, **kw) for bar, s in sigmas.items()}
        if args.check:
            print(f"w{w:02d}: {check(z, zb, refs['main'], params, n_frames=min(wf, n_total - w * wf), **kw)} "
                  f"of {z['reason'].size:,} saved reasons differ", flush=True)
        jobs += [delayed(one)(args.run, w, float(pc.offset_s), tt, sigmas, refs, args.seconds, args.seed,
                              tuple(args.traces), bool(args.times))
                 for tt in args.tetrodes]
    out = Parallel(n_jobs=args.jobs)(jobs)
    rows = [part[0] for part in out] if args.times else out
    pd.DataFrame([r for part in rows for r in part]).to_csv(args.out, index=False)
    if args.times:
        kept = [k for part in out for k in part[1]]
        n = np.array([k["frame"].size for k in kept], np.int64)
        np.savez(args.times, **{c: np.repeat([k[c] for k in kept], n) for c in ("window", "tetrode", "trace", "bar")},
                 unit=np.concatenate([k["unit"] for k in kept]).astype(np.int64),
                 frame=np.concatenate([k["frame"] for k in kept]).astype(np.int64))


if __name__ == "__main__":
    main()
