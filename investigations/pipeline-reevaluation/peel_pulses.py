"""Peel on TTM-003-48H's laser pulses: how much of the driven cells' activity inside the pulses it fits with the bank as
it stands, and with an in-pulse template added for each driven unit.

For each pulse window of the carry (run main) and each tetrode holding a unit the carry called a sustained responder in
4 or more windows: the bank the carry matched in that window (bankin_wNN, whitened), peel (peelmatch.PeelMatch, edge
8, no confidence field) on the tetrode's whitened traces from 2 s before the window's first pulse (at a whole second
of the window, so peel's 1 s chunks fall where a matching of the whole window puts them) to 2 s after its last, with
the noise fit made on the whole window from 60 pieces of 1 s spread over it. Variants:
- peel: the bank;
- peel + in-pulse: the bank and, for each driven unit, its events' mean inside pulses from 15 ms after onset
  (pulse_shapes.py, unit_window_means.npz) over the other pulse windows, weighted by their event counts, as an extra
  template with peel's default priors; the fits from onset to 5 ms after offset come from this matching and the rest
  from the bank's, and a fit of an in-pulse template counts as its unit's;
- the same with the in-pulse templates' expected rate set to the unit's rate of kept events inside pulses
  (pulse_shapes.py counts) instead of 5 Hz, and with their theta offset at 20, 10 or 0 (the bank's stays at 20);
- circus-omp, every fit, and circus-omp, accepted: the carry's own fits.
Measures, per variant, tetrode and window:
- events: the driven units' events inside pulses that pulse_shapes.py kept (a 4 sd peak within 10 samples), from
  onset to 15 ms and from 15 ms to offset, by whether a fit of the same unit, else of another unit, lies within 10
  samples;
- peaks: negative peaks of 4 noise sd or more on any wire, at least 0.5 ms apart, from 15 ms after onset to offset
  and in a control span as long from 500 ms after onset, by whether any fit, and a fit of a driven unit, lies within
  10 samples; and the fits there, and those with such a peak within 10 samples;
- fits of each unit from 15 ms after onset to offset and in the control spans, with those of its in-pulse template,
  and those the in-pulse template makes in the same span when it is not limited to the pulses (summed over windows).
Writes OUT_PREFIX_events.csv, _peaks.csv and _rates.csv.
PYTHONPATH=~/projects/peel/src NUMBA_CACHE_DIR=... ~/projects/ttm-ws/.venv/bin/python peel_pulses.py RUN_DIR
    SHAPES_BULK SHAPES_PREFIX OUT_PREFIX [--windows 24,28] [--jobs 12]"""
import argparse
import ast
import hashlib
import json
import pathlib
import subprocess
import sys

sys.dont_write_bytecode = True

import numpy as np
import pandas as pd
import peelmatch
from joblib import Parallel, delayed
from scipy.signal import find_peaks
from spikeinterface.core import Templates
from spikeinterface.core.node_pipeline import run_node_pipeline

from ttm import carry as cr
from ttm.matching import group_templates

ROOT = pathlib.Path(__file__).resolve().parents[2]
NB, PAD_S, POST_MS, ONSET_MS, CONTROL_MS = 30, 2.0, 5.0, 15.0, 500.0
NEAR, DET_SD, DET_GAP_MS, TWIN = 10, 4.0, 0.5, 100_000
THETA, RATE = 20.0, 5.0
VARIANTS = [("peel + in-pulse", THETA, "default"), ("peel + in-pulse, in-pulse rate", THETA, "in-pulse"),
            ("peel + in-pulse, in-pulse rate, theta 10", 10.0, "in-pulse"),
            ("peel + in-pulse, in-pulse rate, theta 0", 0.0, "in-pulse")]
MIN_WINDOWS_SUSTAINED = 4


def near(sorted_frames, f, d=NEAR):
    if len(sorted_frames) == 0:
        return np.zeros(len(f), bool)
    i = np.searchsorted(sorted_frames, f)
    lo = np.abs(f - sorted_frames[np.clip(i - 1, 0, len(sorted_frames) - 1)])
    hi = np.abs(sorted_frames[np.clip(i, 0, len(sorted_frames) - 1)] - f)
    return np.minimum(lo, hi) <= d


def peel(blk, tpl, fit, **kw):
    node = peelmatch.PeelMatch(blk, tpl, noise_fit=fit, edge=8, confidence=False, **kw)
    return run_node_pipeline(blk, [node], {"n_jobs": 1, "chunk_duration": "1s", "progress_bar": False},
                             job_name="peel", squeeze_output=True, names=["spikes"])



def job(run, inp, params, w, g, driven, on, off, means, events, in_rates):
    drop = ast.literal_eval(inp["dropped_channels"]) if inp.get("dropped_channels") else []
    _, rec = cr._open(inp["binary"], np.load(inp["whitening"])["W"], drop)
    fs = rec.get_sampling_frequency()
    wf = int(params.window_s * fs)
    a, b = w * wf, min((w + 1) * wf, rec.get_num_frames())
    m = (on >= a) & (on < b)
    pon, poff = on[m], off[m]
    s0 = a + max(0, int((pon[0] - a) / fs - PAD_S)) * int(fs)
    s1 = min(b, poff[-1] + int(PAD_S * fs))
    bank = cr.Bank.load(run / "carry" / f"bankin_w{w:02d}.npz")
    groups = np.asarray(rec.get_property("group")).astype(int)
    units = np.flatnonzero(bank.group == g)
    channels = np.flatnonzero(groups == g)
    tpl = group_templates(bank.templates(rec, NB), units, channels)
    ids = bank.ids[units]
    sub = rec.frame_slice(a, b).select_channels(np.asarray(rec.channel_ids)[channels])
    fit = peelmatch.fit_noise(sub, ar_pieces=60)
    blk = sub.frame_slice(s0 - a, s1 - a)
    post = int(POST_MS * 1e-3 * fs)
    dr = [u for u in driven if u in set(ids.tolist())]

    def spikes_to(sp, unit_ids):
        return sp["sample_index"].astype(np.int64) + s0, np.asarray(unit_ids)[sp["cluster_index"]]

    fits, raw2 = {}, {}
    f1, u1 = spikes_to(peel(blk, tpl, fit), ids)
    fits["peel"] = (f1, u1)
    dense = tpl.get_dense_templates().astype(np.float32)
    twins, tids, trates = [], [], []
    for u in dr:
        ws = [k for k in means if k[0] == u and k[1] != w]
        if not ws:
            continue
        n = np.array([means[k][1] for k in ws], float)
        twins.append(sum(ni * means[k][0] for ni, k in zip(n, ws)) / n.sum())
        tids.append(TWIN + u)
        trates.append(in_rates[u])
    for name, theta_twin, rate_twin in VARIANTS:
        if not twins:
            fits[name], raw2[name] = (f1, u1), (f1, u1)
            continue
        T2 = np.concatenate([dense, np.stack(twins).astype(np.float32)])
        tpl2 = Templates(templates_array=T2, sampling_frequency=fs, nbefore=NB, is_in_uV=False,
                         channel_ids=np.asarray(blk.channel_ids), unit_ids=np.r_[ids, tids], probe=None)
        K, D = len(ids), len(tids)
        kw = dict(theta_offset=np.r_[np.full(K, THETA), np.full(D, theta_twin)],
                  rates=np.r_[np.full(K, RATE), np.asarray(trates) if rate_twin == "in-pulse" else np.full(D, RATE)])
        f2, u2 = spikes_to(peel(blk, tpl2, fit, **kw), np.r_[ids, tids])
        raw2[name] = (f2, u2)
        inside = cr.in_intervals(f2, pon, poff + post)
        keep1 = ~cr.in_intervals(f1, pon, poff + post)
        f = np.r_[f1[keep1], f2[inside]]
        u = np.r_[u1[keep1], u2[inside]]
        o = np.argsort(f, kind="stable")
        fits[name] = (f[o], u[o])
    z = np.load(run / "carry" / f"spikes_w{w:02d}.npz")
    mz = np.isin(z["unit"], ids) & (z["frame"] >= s0) & (z["frame"] < s1) & (z["reason"] != 5)
    fits["circus-omp, every fit"] = (z["frame"][mz], z["unit"][mz])
    ma = mz & (z["reason"] == 0)
    fits["circus-omp, accepted"] = (z["frame"][ma], z["unit"][ma])

    x = blk.get_traces().astype(np.float32)
    known = [means[k][2] for k in means if k[0] in dr and k[1] == w]
    noise = known[0] if known else np.median(np.abs(x), axis=0) / 0.6745
    y = (x / noise).min(axis=1)
    pk = find_peaks(-y, height=DET_SD, distance=max(1, int(DET_GAP_MS * 1e-3 * fs)))[0] + s0
    o15, c0 = int(ONSET_MS * 1e-3 * fs), int(CONTROL_MS * 1e-3 * fs)
    spans = {"pulse 15 ms-offset": (pon + o15, poff), "control": (pon + c0, pon + c0 + (poff - pon - o15))}
    ev = events[(events.window == w) & events.unit.isin(dr)]
    rows_e, rows_p, rows_r = [], [], []
    for variant, (f, u) in fits.items():
        base = np.where(u >= TWIN, u - TWIN, u)
        order = np.argsort(f, kind="stable")
        f, base, tw = f[order], base[order], (u[order] >= TWIN)
        for uu in dr:
            e = ev[ev.unit == uu]
            fe = e.frame.to_numpy()
            mine = np.sort(f[base == uu])
            other = np.sort(f[base != uu])
            hit = near(mine, fe)
            hit_o = ~hit & near(other, fe)
            for tb, msk in (("0-15 ms", e.t_ms.to_numpy() < 15), ("15 ms-offset", e.t_ms.to_numpy() >= 15)):
                rows_e.append(dict(variant=variant, window=w, tetrode=f"TT{g + 1}", unit=uu, tbin=tb, n=int(msk.sum()),
                                   found=int((hit & msk).sum()), found_other=int((hit_o & msk).sum())))
        drv = np.sort(f[np.isin(base, dr)])
        allf = np.sort(f)
        pks = np.sort(pk)
        fr2, ur2 = raw2.get(variant, (np.zeros(0, np.int64), np.zeros(0, np.int64)))
        for sname, (st, en) in spans.items():
            inn = cr.in_intervals(pk, st, en)
            infit = cr.in_intervals(f, st, en)
            rows_p.append(dict(variant=variant, window=w, tetrode=f"TT{g + 1}", span=sname, n=int(inn.sum()),
                               any_fit=int((inn & near(allf, pk)).sum()), driven_fit=int((inn & near(drv, pk)).sum()),
                               fits=int(infit.sum()), fits_with_peak=int((infit & near(pks, f)).sum())))
            secs = float((en - st).sum() / fs)
            inraw = cr.in_intervals(fr2, st, en)
            for uu in ids:
                rows_r.append(dict(variant=variant, window=w, tetrode=f"TT{g + 1}", unit=int(uu), driven=uu in dr,
                                   span=sname, n=int((infit & (base == uu)).sum()),
                                   n_twin=int((infit & (base == uu) & tw).sum()),
                                   n_twin_unrestricted=int((inraw & (ur2 == TWIN + uu)).sum()), seconds=secs))
    return rows_e, rows_p, rows_r


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("run")
    ap.add_argument("shapes_bulk")
    ap.add_argument("shapes_prefix")
    ap.add_argument("out_prefix")
    ap.add_argument("--windows", default=None)
    ap.add_argument("--jobs", type=int, default=12)
    args = ap.parse_args()
    run, bulk = pathlib.Path(args.run), pathlib.Path(args.shapes_bulk)
    cpj = json.load(open(run / "carry_params.json"))
    inp = cpj["inputs"]
    params = cr.CarryParams(**{k: v for k, v in cpj["params"].items() if k in cr.CarryParams.__dataclass_fields__})
    rec = cr.open_sorting_recording(inp["binary"])
    fs = rec.get_sampling_frequency()
    assert fs == int(fs)
    pulses = pathlib.Path(inp["pulses"])
    on, off = cr.read_pulses(pulses if pulses.is_absolute() else ROOT / pulses, fs)
    sus, unit_group = {}, {}
    for f in sorted((run / "carry").glob("bank_w*.npz")):
        bk = np.load(f)
        for u in bk["sustained"]:
            sus[int(u)] = sus.get(int(u), 0) + 1
            unit_group[int(u)] = int(bk["group"][np.flatnonzero(bk["ids"] == u)[0]])
    tetrodes = sorted({unit_group[u] for u, n in sus.items() if n >= MIN_WINDOWS_SUSTAINED})
    z = np.load(bulk / "unit_window_means.npz")
    means = {}
    for k in z.files:
        u, w, kind = k.split("|")
        if kind == "M15":
            uu, ww = int(u[1:]), int(w[1:])
            noise = z[f"{u}|{w}|noise"]
            means[(uu, ww)] = (z[k] * noise[None], int(z[f"{u}|{w}|n15"]), noise)
    driven = sorted({u for u, _ in means if unit_group.get(u) in tetrodes})
    events = pd.concat([pd.read_parquet(bulk / f"spikes_u{u}.parquet") for u in driven])
    events = events[events.set == "in"]
    counts = pd.read_csv(f"{args.shapes_prefix}_counts.csv").groupby("unit")[["confirmed_in", "pulse_s"]].sum()
    in_rates = {u: float(counts.confirmed_in[u] / counts.pulse_s[u]) for u in driven}
    print(f"in-pulse rates (Hz): { {u: round(r, 1) for u, r in in_rates.items()} }", flush=True)
    wf = int(params.window_s * fs)
    pwins = sorted(set((on // wf).tolist()))
    if args.windows:
        pwins = [w for w in pwins if w in {int(v) for v in args.windows.split(",")}]
    src = pathlib.Path(peelmatch.__file__).resolve().parent
    rev = subprocess.run(["git", "-C", str(src), "rev-parse", "HEAD"], capture_output=True, text=True).stdout.strip()
    md5 = {p.name: hashlib.md5(p.read_bytes()).hexdigest() for p in sorted(src.glob("*.py"))}
    print(f"peelmatch {peelmatch.__version__} at {src}, commit {rev}, {md5}", flush=True)
    print(f"tetrodes {[f'TT{g + 1}' for g in tetrodes]}; driven units {driven}; windows {pwins}", flush=True)
    jobs = [(w, g) for w in pwins for g in tetrodes]
    out = Parallel(n_jobs=args.jobs, verbose=5)(
        delayed(job)(run, inp, params, w, g, driven, on, off, means, events, in_rates) for w, g in jobs)
    for i, name in enumerate(("events", "peaks")):
        pd.DataFrame([r for o in out for r in o[i]]).to_csv(f"{args.out_prefix}_{name}.csv", index=False)
    rates = pd.DataFrame([r for o in out for r in o[2]])
    rates.groupby(["variant", "tetrode", "unit", "driven", "span"], as_index=False)[
        ["n", "n_twin", "n_twin_unrestricted", "seconds"]].sum().to_csv(f"{args.out_prefix}_rates.csv", index=False)


if __name__ == "__main__":
    main()
