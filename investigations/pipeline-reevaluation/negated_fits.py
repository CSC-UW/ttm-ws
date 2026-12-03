"""circus-omp's fits on a run's native traces and on two surrogates without spikes, with stock and gated selection.

Noise is symmetric in sign and a spike of a template's shape mostly does not survive negation, so fits on the
negated traces estimate what a selection fits in noise alone; on a dense tetrode they also include fits to the
negated spikes of other units. The phase surrogate gives every frequency of the chunk the same random phase shift
on all channels, which keeps the auto- and cross-spectra and destroys the spikes' shapes (their power stays, as
noise). For each given window and tetrode, on SECONDS of the
run's whitened traces from OFFSET seconds into the window, with the bank the run matched in that window
(bankin_wNN.npz and its sigma) and its carry parameters: per selection (--selections: "stock"; "gated", the pin's
select_within_bounds, which returns the fits omp_gated.py did on the pin before 2026-12-03; "masked" and "unblocked"
from omp_masked.py), trace ("native", "negated", "phase"), admission and template, the fits circus-omp returns and the fits by reason.
Admissions are spike_scores and admit without pulses or bad periods, on four residuals: "carry", left by every
returned fit, as the carry does; and, from the carry's admission and rescored once, "admitted", left by the fits it
admitted, "mf45", left by those and the fits whose own size is at or over the snr floor (a x template norm / sigma),
and "snr45", left by those it admitted and the fits whose carry snr is at or over the floor. Per selection other than
stock, trace and admission, "shared" counts the template's accepted spikes that stock also accepts (same template
within 1 sample). OUT_cos.csv: per window, tetrode, trace, selection and admission, the histogram
of cos_pl (bins of 0.02 from -1 to 1) of the fits whose snr is at or over the floor, before the shape floor.
~/projects/ttm-ws/.venv/bin/python negated_fits.py RUN OUT.csv [--windows 5] [--tetrodes 4 5 9 10 13 14]
    [--seconds 60] [--offset 600] [--traces native negated phase] [--seed 0] [--jobs 12]
    [--selections stock gated]
"""
import argparse
import ast
import json

import numpy as np
import omp_masked
import pandas as pd
from joblib import Parallel, delayed
from spikeinterface.core import NumpyRecording
from spikeinterface.core.node_pipeline import run_node_pipeline
from ttm import capture as cp
from ttm import carry as cr
from ttm.matching import PerGroupMatching

REASONS = {0: "accepted", 1: "floor", 2: "shape", 3: "refractory", 5: "bad_period"}
ADMISSIONS = ("carry", "admitted", "mf45", "snr45")
COS_BINS = np.linspace(-1.0, 1.0, 101)
SELECTIONS = {"stock": ("circus-omp", {}), "gated": ("circus-omp", {"select_within_bounds": True}),
              "masked": ("circus-omp-masked", {"select_within_bounds": True}),
              "unblocked": ("circus-omp-unblocked", {"select_within_bounds": False})}


def phase_surrogate(x, rng):
    """``x`` (samples, channels) with one random phase shift per frequency, the same on every channel."""
    X = np.fft.rfft(x.astype(np.float64), axis=0)
    ph = np.exp(1j * rng.uniform(0.0, 2 * np.pi, X.shape[0]))
    ph[0] = 1.0
    if x.shape[0] % 2 == 0:
        ph[-1] = 1.0
    return np.fft.irfft(X * ph[:, None], n=x.shape[0], axis=0).astype(np.float32)


def one(run, w, tt, seconds, offset, traces, seed, selections):
    omp_masked.register()
    cpj = json.load(open(f"{run}/carry_params.json"))
    inp = cpj["inputs"]
    params = cr.CarryParams(**{k: v for k, v in cpj["params"].items() if k in cr.CarryParams.__dataclass_fields__})
    drop = ast.literal_eval(inp["dropped_channels"]) if inp.get("dropped_channels") else []
    _, rec = cr._open(inp["binary"], np.load(inp["whitening"])["W"], drop)
    fs = rec.get_sampling_frequency()
    wf = int(params.window_s * fs)
    a = w * wf + int(offset * fs)
    b = a + int(seconds * fs)
    z = np.load(f"{run}/carry/bankin_w{w:02d}.npz")
    keep = z["group"] == tt - 1
    if not keep.any():
        return [], []
    bank = cr.Bank(z["ids"][keep], z["group"][keep], z["T"][keep])
    sigma = z["sigma"][keep]
    bounds = cr.amplitude_bounds(bank, sigma, params)
    nch = int((np.asarray(rec.get_property("group")).astype(int) == tt - 1).sum())
    T = bank.T[:, :, :nch]
    x0 = cp.load_tetrode_traces(rec, tt - 1, a, b)
    noise, _ = cp.noise_mad_excised(x0)
    ids = np.asarray(rec.channel_ids)[cp.tetrode_channel_indices(rec, tt - 1)]
    rng = np.random.default_rng([seed, w, tt])
    tn = np.sqrt((T.astype(np.float64) ** 2).sum(axis=(1, 2)))
    rows, hists = [], []
    for trace in traces:
        x = {"native": lambda: x0, "negated": lambda: -x0, "phase": lambda: phase_surrogate(x0, rng)}[trace]()
        win = NumpyRecording([x], sampling_frequency=fs, channel_ids=ids)
        win.set_channel_locations(rec.get_channel_locations(channel_ids=ids))
        win.set_property("group", np.full(ids.size, tt - 1))
        acc_by = {}
        for sel in selections:
            method, kw = SELECTIONS[sel]
            node = PerGroupMatching(win, bank.templates(win, params.nbefore), method=method, amplitudes=bounds, **kw)
            sp = run_node_pipeline(win, [node], {"n_jobs": 1, "chunk_duration": "1s", "progress_bar": False},
                                   job_name="match", squeeze_output=True, names=["spikes"])
            node.clean()
            o = np.argsort(sp["sample_index"], kind="stable")
            fl = sp["sample_index"][o].astype(np.int64)
            lab = sp["cluster_index"][o].astype(np.int64)
            amp = cr.guard_amplitudes(sp["amplitude"][o].astype(np.float64), params)

            def score_admit(model_amps):
                sc = cr.spike_scores(x, fl, lab, model_amps, T, noise, sigma, params.nbefore, params.nafter)
                reason, _ = cr.admit(fl + a, lab, amp, sc["snr"], sc["cos_pl"], len(T), params, fs=fs, a=a,
                                     n_frames=x.shape[0])
                return reason, sc

            r0, sc0 = score_admit(amp)
            out = {"carry": (r0, sc0)}
            out["admitted"] = score_admit(np.where(r0 == 0, amp, 0.0))
            out["mf45"] = score_admit(np.where((r0 == 0) | (amp * tn[lab] / sigma[lab] >= params.snr_floor), amp, 0.0))
            out["snr45"] = score_admit(np.where((r0 == 0) | (sc0["snr"] >= params.snr_floor), amp, 0.0))
            for adm, (reason, sc) in out.items():
                acc_by[sel, adm] = (fl[reason == 0], lab[reason == 0])
                c = sc["cos_pl"][sc["snr"] >= params.snr_floor]
                hists.append(dict(window=w, tetrode=tt, trace=trace, selection=sel, admission=adm,
                                  **{f"c{e:+.2f}": int(n) for e, n in zip(COS_BINS[:-1], np.histogram(c, COS_BINS)[0])}))
                for k, uid in enumerate(bank.ids):
                    m = lab == k
                    rej = m & (reason != 0)
                    rows.append(dict(window=w, tetrode=tt, unit=int(uid), lower_bound=float(bounds[k, 0]),
                                     norm_over_sigma=float(np.sqrt((T[k].astype(np.float64) ** 2).sum()) / sigma[k]),
                                     selection=sel, trace=trace, admission=adm, seconds=seconds,
                                     fits=int(m.sum()),
                                     **{name: int(np.sum(m & (reason == r))) for r, name in REASONS.items()},
                                     median_snr_rejected=float(np.median(sc["snr"][rej])) if rej.any() else np.nan))
        for adm, other in ((adm, o) for adm in ADMISSIONS for o in selections if o != "stock"):
            if "stock" not in selections:
                break
            fs_, ls_ = acc_by["stock", adm]
            fg, lg = acc_by[other, adm]
            span = b - a + 10
            ks, kg = np.sort(ls_ * span + fs_), lg * span + fg
            hit = np.zeros(kg.size, bool)
            for d in (0, -1, 1):
                i = np.clip(np.searchsorted(ks, kg + d), 0, max(ks.size - 1, 0))
                hit |= (ks[i] == kg + d) if ks.size else False
            for r in rows:
                if r["trace"] == trace and r["admission"] == adm and r["selection"] == other:
                    k = int(np.flatnonzero(bank.ids == r["unit"])[0])
                    r["shared"] = int(np.sum(hit & (lg == k)))
    return rows, hists


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("run")
    ap.add_argument("out")
    ap.add_argument("--windows", type=int, nargs="+", default=[5])
    ap.add_argument("--tetrodes", type=int, nargs="+", default=[4, 5, 9, 10, 13, 14])
    ap.add_argument("--seconds", type=float, default=60.0)
    ap.add_argument("--offset", type=float, default=600.0)
    ap.add_argument("--traces", nargs="+", default=["native", "negated", "phase"])
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--jobs", type=int, default=12)
    ap.add_argument("--selections", nargs="+", default=["stock", "gated"])
    args = ap.parse_args()
    parts = Parallel(n_jobs=args.jobs)(delayed(one)(args.run, w, tt, args.seconds, args.offset, args.traces, args.seed,
                                                    args.selections)
                                       for w in args.windows for tt in args.tetrodes)
    R = pd.DataFrame([r for p in parts for r in p[0]])
    R.to_csv(args.out, index=False)
    pd.DataFrame([h for p in parts for h in p[1]]).to_csv(args.out.removesuffix(".csv") + "_cos.csv", index=False)
    S = R.groupby(["window", "tetrode", "admission", "selection", "trace"])[["fits", "accepted", "shared"]].sum(
        min_count=1).unstack("trace")
    pd.set_option("display.width", 250)
    print(S.to_string())


if __name__ == "__main__":
    main()
