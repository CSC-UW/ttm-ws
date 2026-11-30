"""An in-pulse hybrid on TTM-003-48H: a driven cell's spikes planted on other tetrodes in the same laser pulses, and
peel's found and false fits for that cell with and without an in-pulse template at several priors.

Donors are units whose in-pulse events are one cell's by their intervals (pulse_shapes.py): unit 7 (TT4) and unit
16 (TT6). For each pulse window and each host tetrode (not the donor's), on the whitened traces of the block
peel_pulses.py matches (2 s before the window's first pulse to 2 s after its last):
- truth: the donor's events joined without chaining (largest fit first, fits within 45 samples of it joined) with a
  4 sd peak within 10 samples, inside pulses any admission reason, outside the pulse exclusion only those whose
  largest fit was accepted, each at the shift within 2 samples that best matches the donor's reference R
  (pulse_shapes.py's unit_window_means.npz); at most about 4 % of unit 7's in-pulse events are not the cell's
  (pulse_shapes.py intervals, an upper bound under independence);
- plants, in units of each tetrode's noise sd per wire, so a planted spike keeps the donor's signal to noise:
  "none", nothing planted; "sized", each event's scale on R times its time bin's mean in-pulse shape in this window
  (0 to 15, 15 to 50, 50 to 100, 100 ms to offset), or R outside pulses; "real", the donor's traces less its other
  units' accepted fits over the union of the events' windows (-30 to +60 samples), with 8-sample cosine edges;
- matching: peel (peelmatch, edge 8, noise fit on 60 pieces of 1 s spread over the host's window) with the host's
  bank plus the donor's R, and variants that, inside the pulses (onset to 5 ms after offset), add an in-pulse template
  (the mean of a unit's events from 15 ms after onset over the other pulse windows) for the donor and for each of the
  host's driven units, at peel's defaults, at each unit's in-pulse rate, and at that rate with theta offset 15, 10, 5
  and 0; and at theta offset 10 with the donor's in-pulse template only.
Scores per donor, host, window, plant kind, variant and span (0 to 15 ms, 15 ms to offset, a control span as long
from 500 ms after onset): planted events, those with a fit of the donor (R or its in-pulse template) within 10
samples, the donor's fits and those within 10 samples of a planted event, those of the rest within 90 samples of
one, the same share for random times in the span (chance), and each host unit's fits, with its in-pulse
template's, summed over windows. Tetrodes whose wire count differs from the donor's are skipped. In "none" every fit of the
donor's templates is false; "sized" meets nearly its own shape, so its found figures are an upper bound.
Writes OUT_PREFIX_scores.csv and OUT_PREFIX_host.csv.
PYTHONPATH=~/projects/peel/src NUMBA_CACHE_DIR=... ~/projects/ttm-ws/.venv/bin/python pulse_hybrid.py RUN_DIR
    SHAPES_BULK SHAPES_PREFIX OUT_PREFIX [--windows 24,28] [--jobs 12]"""
import argparse
import ast
import json
import pathlib
import sys

sys.dont_write_bytecode = True

import numpy as np
import pandas as pd
import peelmatch
from joblib import Parallel, delayed
from scipy.signal import find_peaks
from spikeinterface.core import NumpyRecording, Templates

from peel_pulses import RATE, THETA, near, peel
from pulse_shapes import nms, realign
from ttm import capture as cp
from ttm import carry as cr

ROOT = pathlib.Path(__file__).resolve().parents[2]
NB, NA, PAD, L = 30, 60, 2, 90
PAD_S, POST_MS, ONSET_MS, CONTROL_MS, EXCL_MS = 2.0, 5.0, 15.0, 500.0, 100.0
NEAR, NEAR_PLANT, REFR, DET_SD, DET_GAP_MS, EDGE = 10, 90, 45, 4.0, 0.5, 8
DONORS = {7: [8, 9, 10], 16: [3, 8, 10]}
VARIANTS = [("peel + in-pulse", THETA, "default", True), ("peel + in-pulse, in-pulse rate", THETA, "in-pulse", True),
            ("peel + in-pulse, in-pulse rate, theta 15", 15.0, "in-pulse", True),
            ("peel + in-pulse, in-pulse rate, theta 10", 10.0, "in-pulse", True),
            ("peel + in-pulse, in-pulse rate, theta 5", 5.0, "in-pulse", True),
            ("peel + in-pulse, in-pulse rate, theta 0", 0.0, "in-pulse", True),
            ("peel + in-pulse, in-pulse rate, theta 10, donor only", 10.0, "in-pulse", False)]
TBINS = [(0.0, 15.0), (15.0, 50.0), (50.0, 100.0), (100.0, 1e9)]
DONOR, TWIN = 900_000, 100_000
CHANCE_PER_PULSE = 50


def place(n, frames, waves):
    """Sum of waves (k, L, C) placed with sample NB at frames, in an (n, C) array."""
    out = np.zeros((n, waves.shape[2]), np.float32)
    for f, wv in zip(frames, waves):
        a, b = f - NB, f - NB + L
        lo, hi = max(a, 0), min(b, n)
        if hi > lo:
            out[lo:hi] += wv[lo - a:hi - a]
    return out


def union_mask(n, frames):
    """1 over the union of the events' windows, with cosine edges of EDGE samples inside each stretch's ends."""
    m = np.zeros(n, np.float32)
    for f in frames:
        m[max(f - NB, 0):min(f + NA, n)] = 1
    d = np.diff(np.r_[0, m, 0])
    starts, ends = np.flatnonzero(d == 1), np.flatnonzero(d == -1)
    ramp = 0.5 - 0.5 * np.cos(np.pi * (np.arange(EDGE) + 0.5) / EDGE)
    for s, e in zip(starts, ends):
        k = min(EDGE, (e - s) // 2)
        m[s:s + k] *= ramp[:k]
        m[e - k:e] *= ramp[::-1][EDGE - k:] if k < EDGE else ramp[::-1]
    return m


def job(run, inp, params, u, w, hosts, on, off, means, in_rates):
    in_rate = in_rates[u]
    drop = ast.literal_eval(inp["dropped_channels"]) if inp.get("dropped_channels") else []
    _, rec = cr._open(inp["binary"], np.load(inp["whitening"])["W"], drop)
    fs = rec.get_sampling_frequency()
    wf = int(params.window_s * fs)
    a, b = w * wf, min((w + 1) * wf, rec.get_num_frames())
    m = (on >= a) & (on < b)
    pon, poff, pid = on[m], off[m], np.flatnonzero(m)
    s0 = a + max(0, int((pon[0] - a) / fs - PAD_S)) * int(fs)
    s1 = min(b, poff[-1] + int(PAD_S * fs))
    n = s1 - s0
    post, c0, o15 = int(POST_MS * 1e-3 * fs), int(CONTROL_MS * 1e-3 * fs), int(ONSET_MS * 1e-3 * fs)
    excl = int(EXCL_MS * 1e-3 * fs)
    X = rec.get_traces(start_frame=s0, end_frame=s1).astype(np.float32)
    groups = np.asarray(rec.get_property("group")).astype(int)
    bank = cr.Bank.load(run / "carry" / f"bankin_w{w:02d}.npz")
    z = np.load(run / "carry" / f"spikes_w{w:02d}.npz")
    if u not in set(bank.ids.tolist()) or (u, w) not in means["R"]:
        return [], []
    g_d = int(bank.group[np.flatnonzero(bank.ids == u)[0]])
    cd = np.flatnonzero(groups == g_d)
    xd = X[:, cd]
    gi = np.flatnonzero(bank.group == g_d)
    Tg = np.ascontiguousarray(bank.T[gi][:, :, :len(cd)], dtype=np.float32)
    sel = np.isin(z["unit"], bank.ids[gi]) & (z["frame"] >= s0 - L) & (z["frame"] < s1 + L)
    fr, un, amp, rs = z["frame"][sel], z["unit"][sel], z["a"][sel], z["reason"][sel]
    lut = {int(v): i for i, v in enumerate(bank.ids[gi])}
    k_ = np.array([lut[int(v)] for v in un], np.int64)
    oth = (un != u) & (rs == 0)
    mo = np.zeros_like(xd)
    cr.add_spikes(mo, fr[oth] - s0, k_[oth], amp[oth].astype(np.float32), Tg, NB)
    nd = means["noise"][(u, w)]
    xo = (xd - mo) / nd
    R = means["R"][(u, w)]
    y = (xd / nd).min(axis=1)
    pk = find_peaks(-y, height=DET_SD, distance=max(1, int(DET_GAP_MS * 1e-3 * fs)))[0] + s0
    mu = (un == u) & (rs != 5)
    fe, ae, re_ = fr[mu], amp[mu], rs[mu]
    kp = nms(fe, ae, REFR)
    f, acc = fe[kp], re_[kp] == 0
    ok = (f - s0 >= NB + PAD) & (f - s0 + NA + PAD <= n) & near(np.sort(pk), f)
    f, acc = f[ok], acc[ok]
    inside = cr.in_intervals(f, pon, poff)
    outside = ~cr.in_intervals(f, pon, poff + excl) & acc
    f = f[inside | outside]
    inside = cr.in_intervals(f, pon, poff)
    S = cp.snippets(xo, f - s0, nbefore=NB + PAD, nafter=NA + PAD)
    A, sh = realign(S, R)
    tf = f + sh
    scale = np.einsum("ntc,tc->n", A, R) / (R ** 2).sum()
    j = np.searchsorted(pon, tf, side="right") - 1
    t_ms = np.where(inside, (tf - pon[np.clip(j, 0, None)]) / fs * 1e3, np.nan)
    shapes = np.repeat(R[None], len(tf), axis=0)
    for lo, hi in TBINS:
        bm = inside & (t_ms >= lo) & (t_ms < hi)
        if bm.sum() >= 5:
            M = A[bm].mean(axis=0)
            shapes[bm] = M / ((M * R).sum() / (R ** 2).sum())
    sized_sigma = shapes * scale[:, None, None]
    mask = union_mask(n, tf - s0)
    def lowo(unit):
        ws = [k for k in means["M15"] if k[0] == unit and k[1] != w]
        if not ws:
            return None
        nn = np.array([means["n15"][k] for k in ws], float)
        return sum(ni * means["M15"][k] for ni, k in zip(nn, ws)) / nn.sum()

    twin_sigma = lowo(u)
    rng = np.random.default_rng(10_000 + 100 * w + u)
    spans = {"0-15 ms": (pon, pon + o15), "15 ms-offset": (pon + o15, poff),
             "control": (pon + c0, pon + c0 + (poff - pon - o15))}
    rand = {s: np.sort((st[:, None] + rng.random((len(st), CHANCE_PER_PULSE)) * (en - st)[:, None]).astype(np.int64).ravel())
            for s, (st, en) in spans.items()}
    rows_s, rows_h = [], []
    for g_h in hosts:
        ch = np.flatnonzero(groups == g_h)
        if len(ch) != len(cd) or g_h == g_d:
            continue
        xh = X[:, ch]
        nh = cp.noise_mad_excised(xh)[0].astype(np.float32)
        gh = np.flatnonzero(bank.group == g_h)
        ids_h = bank.ids[gh]
        Th = bank.T[gh][:, :, :len(ch)].astype(np.float32)
        sub = rec.frame_slice(a, b).select_channels(np.asarray(rec.channel_ids)[ch])
        fit = peelmatch.fit_noise(sub, ar_pieces=60)
        T1 = np.concatenate([Th, (R * nh)[None]]).astype(np.float32)
        id1 = np.r_[ids_h, DONOR]
        hosted = [(hu, lowo(int(hu))) for hu in ids_h if int(hu) in in_rates and lowo(int(hu)) is not None]
        T2h = np.concatenate([T1] + [(m * nh)[None] for _, m in hosted] + [(twin_sigma * nh)[None]]).astype(np.float32)
        id2h = np.r_[id1, [TWIN + int(hu) for hu, _ in hosted], TWIN + DONOR].astype(np.int64)
        T2d = np.concatenate([T1, (twin_sigma * nh)[None]]).astype(np.float32)
        id2d = np.r_[id1, TWIN + DONOR].astype(np.int64)
        host_rates = np.array([in_rates[int(hu)] for hu, _ in hosted])
        plants = {"none": xh, "sized": xh + place(n, tf - s0, sized_sigma * nh),
                  "real": xh + mask[:, None] * xo * nh}
        for kind, tr in plants.items():
            r = NumpyRecording([np.ascontiguousarray(tr, dtype=np.float32)], sampling_frequency=fs,
                               channel_ids=np.asarray(sub.channel_ids))

            def tpl(T, ids):
                return Templates(templates_array=T, sampling_frequency=fs, nbefore=NB, is_in_uV=False,
                                 channel_ids=np.asarray(sub.channel_ids), unit_ids=ids, probe=None)

            s1p = peel(r, tpl(T1, id1), fit)
            f1, u1 = s1p["sample_index"].astype(np.int64) + s0, id1[s1p["cluster_index"]]
            fits = {"peel": (f1, u1)}
            for name, theta_twin, rate_twin, with_host in VARIANTS:
                K = len(id1)
                T2, id2 = (T2h, id2h) if with_host else (T2d, id2d)
                hr = host_rates if with_host else np.zeros(0)
                inp_ = rate_twin == "in-pulse"
                kw = dict(theta_offset=np.r_[np.full(K, THETA), np.full(len(hr), theta_twin), theta_twin],
                          rates=np.r_[np.full(K, RATE), hr if inp_ else np.full(len(hr), RATE), in_rate if inp_ else RATE])
                s2 = peel(r, tpl(T2, id2), fit, **kw)
                f2, u2 = s2["sample_index"].astype(np.int64) + s0, id2[s2["cluster_index"]]
                ins = cr.in_intervals(f2, pon, poff + post)
                keep1 = ~cr.in_intervals(f1, pon, poff + post)
                ff, uu = np.r_[f1[keep1], f2[ins]], np.r_[u1[keep1], u2[ins]]
                o = np.argsort(ff, kind="stable")
                fits[name] = (ff[o], uu[o])
            truth = np.sort(tf) if kind != "none" else np.zeros(0, np.int64)
            for variant, (ff, uu) in fits.items():
                don = np.sort(ff[(uu == DONOR) | (uu == TWIN + DONOR)])
                for sname, (st, en) in spans.items():
                    tin = truth[cr.in_intervals(truth, st, en)]
                    din = don[cr.in_intervals(don, st, en)]
                    hit = near(din, tin) if len(tin) else np.zeros(0, bool)
                    dnear = near(truth, din) if len(truth) else np.zeros(len(din), bool)
                    dplant = near(truth, din, NEAR_PLANT) if len(truth) else np.zeros(len(din), bool)
                    rows_s.append(dict(donor=u, host=f"TT{g_h + 1}", window=w, kind=kind, variant=variant, span=sname,
                                       truth=len(tin), found=int(hit.sum()), donor_fits=len(din),
                                       donor_fits_true=int(dnear.sum()), donor_fits_false_near_plant=int((dplant & ~dnear).sum()),
                                       chance_n=len(rand[sname]), chance_found=int(near(don, rand[sname]).sum()),
                                       seconds=float((en - st).sum() / fs)))
                    inf = cr.in_intervals(ff, st, en)
                    for hu in ids_h:
                        rows_h.append(dict(donor=u, host=f"TT{g_h + 1}", window=w, kind=kind, variant=variant,
                                           span=sname, unit=int(hu), driven=int(hu) in in_rates,
                                           fits=int((inf & ((uu == hu) | (uu == TWIN + hu))).sum()),
                                           fits_in_pulse_template=int((inf & (uu == TWIN + hu)).sum())))
    return rows_s, rows_h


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
    pulses = pathlib.Path(inp["pulses"])
    on, off = cr.read_pulses(pulses if pulses.is_absolute() else ROOT / pulses, fs)
    zz = np.load(bulk / "unit_window_means.npz")
    means = {"R": {}, "noise": {}, "M15": {}, "n15": {}}
    for k in zz.files:
        uu, ww, kind = k.split("|")
        means[kind][(int(uu[1:]), int(ww[1:]))] = zz[k] if kind != "n15" else int(zz[k])
    counts = pd.read_csv(f"{args.shapes_prefix}_counts.csv").groupby("unit")[["confirmed_in", "pulse_s"]].sum()
    in_rates = {int(u): float(counts.confirmed_in[u] / counts.pulse_s[u]) for u in
                sorted({k[0] for k in means["M15"]}) if u in counts.index}
    wf = int(params.window_s * fs)
    pwins = sorted(set((on // wf).tolist()))
    if args.windows:
        pwins = [w for w in pwins if w in {int(v) for v in args.windows.split(",")}]
    print(f"peelmatch {peelmatch.__version__} at {pathlib.Path(peelmatch.__file__).parent}; donors and hosts "
          f"{ {u: [f'TT{g + 1}' for g in h] for u, h in DONORS.items()} }; in-pulse rates {in_rates}; windows {pwins}",
          flush=True)
    jobs = [(u, w) for u in DONORS for w in pwins]
    out = Parallel(n_jobs=args.jobs, verbose=5)(
        delayed(job)(run, inp, params, u, w, DONORS[u], on, off, means, in_rates) for u, w in jobs)
    sc = pd.DataFrame([r for o in out for r in o[0]])
    sc.groupby(["donor", "host", "kind", "variant", "span"], as_index=False)[
        ["truth", "found", "donor_fits", "donor_fits_true", "donor_fits_false_near_plant", "chance_n", "chance_found",
         "seconds"]].sum().to_csv(f"{args.out_prefix}_scores.csv", index=False)
    host = pd.DataFrame([r for o in out for r in o[1]])
    host.groupby(["donor", "host", "kind", "variant", "span", "unit", "driven"], as_index=False)[
        ["fits", "fits_in_pulse_template"]].sum().to_csv(f"{args.out_prefix}_host.csv", index=False)


if __name__ == "__main__":
    main()
