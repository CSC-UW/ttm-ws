"""An in-pulse hybrid on TTM-003-48H: a driven cell's spikes planted on other tetrodes in the same laser pulses, and
peel's found and false fits for that cell with and without an in-pulse template at several priors.

Donors are units whose in-pulse events are one cell's by their intervals (pulse_shapes.py): unit 7 (TT4) and unit
16 (TT6). For each pulse window and each host tetrode, on the whitened traces of the block peel_pulses.py matches
(2 s before the window's first pulse to 2 s after its last):
- truth: the donor's events joined without chaining (largest fit first, fits within 45 samples of it joined) with a
  4 sd peak within 10 samples, inside pulses any admission reason, outside the pulse exclusion only those whose
  largest fit was accepted, each at the shift within 2 samples that best matches the donor's reference R in that
  window (pulse_shapes.py's unit_window_means.npz); at most about 4 % of unit 7's in-pulse events are not the cell's
  (pulse_shapes.py intervals, an upper bound under independence);
- plants, in units of each tetrode's noise sd per wire, on a support of -50 to +100 samples whose ends outside the
  template's -30 to +60 are cosine ramps: "none", nothing planted; "sized", each event's scale on R times a mean
  shape from this window over the same support, of its time bin inside pulses (0 to 15, 15 to 50, 50 to 100, 100 ms
  to offset) when the bin has 300 events or more, else of all in-pulse events from 15 ms, else of all in-pulse
  events, and of the outside events outside pulses; "real", the donor's traces less its other units' accepted fits
  over the union of the events' -30 to +60, with ramps of 20 samples before and 40 after each stretch; "shrunk", as
  sized but with each event's scale moved toward its group's mean (time bin inside pulses when every bin has 300
  events, else all in-pulse events; outside events) by sqrt(1 - noise variance / scale variance), the noise variance
  being that of the scale measured the same way on background stretches of the same traces (random times of the same
  kind, no fit of the donor within 45 samples), since a measured scale already holds the donor tetrode's noise and a
  sized plant then meets the host's too;
- the donor's own tetrode, unplanted ("native"), with the donor's bank template replaced by the same template the
  hosts get, so that found on hosts can be held against found where the cell is;
- matching: peel (peelmatch, edge 8, noise fit on 60 pieces of 1 s spread over the tetrode's window, which averages
  the background inside and outside pulses) with the tetrode's bank plus the donor's R from the other pulse windows
  (equal weights), and variants that, inside the pulses (onset to 5 ms after offset), add an in-pulse template (the
  mean of a unit's events from 15 ms after onset over the other pulse windows) for the donor and for each of the
  tetrode's other driven units, at peel's defaults, at each unit's in-pulse rate, and at that rate with theta offset
  15, 10, 5 and 0; at theta offset 10 with the donor's in-pulse template only; and, for the matching inside the
  pulses, with the noise fit made inside them instead (one piece of 4,096 samples in each pulse from 15 ms after
  onset, spread_pieces), at the in-pulse rate and theta offsets 20 to 5. What that fit calls noise is partly the
  driven population; its quiet share (the fraction of 64-sample windows it could use) is recorded. An in-pulse fit
  that fails (peelmatch 0.4.0 raises when the autocovariance it estimates is not positive definite, which made the
  level about 0 and the matcher flood in 0.3.0) or has any wire's noise level under a tenth of the window fit's is
  degenerate; its variants are skipped for that tetrode and window, which _degenerate.csv lists, and
  _scores_common.csv sums the scores over the rest. --ar-method burg estimates every noise fit here, the window's
  and the in-pulse one, by Burg's method, which cannot fail that way.
Scores per donor, tetrode, window, plant kind, variant and span (0 to 15 ms, 15 ms to offset, a control span as long
from 500 ms after onset): planted events and those matched one to one (closest first, each used once) by a fit of the
donor (R or its in-pulse template) within 10 samples, the donor's fits, those within 10 samples of a planted event
and those matched, the same share for random times in the span (chance), and each tetrode unit's fits with its
in-pulse template's, summed over windows. In "none" every fit of the donor's templates is false. Also the donor's
templates' energy in peel's units under each tetrode's noise fit, the shapes the plants used, and for the shrink the
variance of the scales, the noise variance, the same for white noise (1 over R's energy in noise units) and the
factor (medians over windows).
Tetrodes whose wire count differs from the donor's are skipped.
Writes OUT_PREFIX_scores.csv, _host.csv, _energy.csv and _shapes.csv. With --sizes-only, instead, peel's own size of
each event (the donor's R alone placed at the event's start and refitted, with a flat amplitude prior and no floor,
as evidence over energy), natively and for each plant kind, from 15 ms after onset to offset and outside pulses, to
OUT_PREFIX_sizes.csv (mean, sd, shares at 0.65 and 0.75 or more, and the mean measured scale of the same events).
PYTHONPATH=~/projects/peel/src NUMBA_CACHE_DIR=... ~/projects/ttm-ws/.venv/bin/python pulse_hybrid.py RUN_DIR
    SHAPES_BULK SHAPES_PREFIX OUT_PREFIX [--windows 24,28] [--jobs 12]"""
import argparse
import ast
import json
import pathlib
import sys
import time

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
EB, EA = 50, 100
CORE = slice(EB - NB, EB - NB + L)
RAMP_IN, RAMP_OUT = EB - NB, EA - NA
PAD_S, POST_MS, ONSET_MS, CONTROL_MS, EXCL_MS = 2.0, 5.0, 15.0, 500.0, 100.0
NEAR, REFR, DET_SD, DET_GAP_MS = 10, 45, 4.0, 0.5
MIN_SHAPE, MIN_OUT = 300, 50
DONORS = {7: [8, 9, 10], 16: [3, 8, 10]}
VARIANTS = [("peel + in-pulse", THETA, "default", True, "window"),
            ("peel + in-pulse, in-pulse rate", THETA, "in-pulse", True, "window"),
            ("peel + in-pulse, in-pulse rate, theta 15", 15.0, "in-pulse", True, "window"),
            ("peel + in-pulse, in-pulse rate, theta 10", 10.0, "in-pulse", True, "window"),
            ("peel + in-pulse, in-pulse rate, theta 5", 5.0, "in-pulse", True, "window"),
            ("peel + in-pulse, in-pulse rate, theta 0", 0.0, "in-pulse", True, "window"),
            ("peel + in-pulse, in-pulse rate, theta 10, donor only", 10.0, "in-pulse", False, "window"),
            ("in-pulse noise fit, in-pulse rate", THETA, "in-pulse", True, "in-pulse"),
            ("in-pulse noise fit, in-pulse rate, theta 15", 15.0, "in-pulse", True, "in-pulse"),
            ("in-pulse noise fit, in-pulse rate, theta 10", 10.0, "in-pulse", True, "in-pulse"),
            ("in-pulse noise fit, in-pulse rate, theta 5", 5.0, "in-pulse", True, "in-pulse")]
PIECE = 4096
DEGEN = 0.1
TBINS = [("0-15 ms", 0.0, 15.0), ("15-50 ms", 15.0, 50.0), ("50-100 ms", 50.0, 100.0), ("100 ms-offset", 100.0, 1e9)]
DONOR, TWIN = 900_000, 100_000
CHANCE_PER_PULSE = 50


def cosine_ramp(k):
    return 0.5 - 0.5 * np.cos(np.pi * (np.arange(k) + 0.5) / k)


TAPER = np.r_[cosine_ramp(RAMP_IN), np.ones(L), cosine_ramp(RAMP_OUT)[::-1]].astype(np.float32)


def place(n, frames, waves):
    """Sum of waves (k, EB + EA, C) placed with sample EB at frames, in an (n, C) array."""
    out = np.zeros((n, waves.shape[2]), np.float32)
    for f, wv in zip(frames, waves):
        a, b = f - EB, f + EA
        lo, hi = max(a, 0), min(b, n)
        if hi > lo:
            out[lo:hi] += wv[lo - a:hi - a]
    return out


def union_mask(n, frames):
    """1 over the union of the events' -NB to +NA, with cosine ramps of RAMP_IN samples before and RAMP_OUT after each
    stretch of that union."""
    core = np.zeros(n, bool)
    for f in frames:
        core[max(f - NB, 0):min(f + NA, n)] = True
    m = core.astype(np.float32)
    d = np.diff(np.r_[0, core.astype(np.int8), 0])
    up, down = cosine_ramp(RAMP_IN), cosine_ramp(RAMP_OUT)[::-1]
    for s in np.flatnonzero(d == 1):
        lo = max(s - RAMP_IN, 0)
        m[lo:s] = np.maximum(m[lo:s], up[RAMP_IN - (s - lo):])
    for e in np.flatnonzero(d == -1):
        hi = min(e + RAMP_OUT, n)
        m[e:hi] = np.maximum(m[e:hi], down[:hi - e])
    return m


def match_one_to_one(fits, truth, d=NEAR):
    """Planted events matched, fits within d of any planted event, and fits matched, pairing closest first with
    each fit and each planted event used once."""
    if len(fits) == 0 or len(truth) == 0:
        return 0, 0, 0
    lo = np.searchsorted(truth, fits - d, side="left")
    hi = np.searchsorted(truth, fits + d, side="right")
    pairs = [(abs(int(fits[i]) - int(truth[j])), i, j) for i in range(len(fits)) for j in range(lo[i], hi[i])]
    within = int((hi > lo).sum())
    used_f, used_t = set(), set()
    for _, i, j in sorted(pairs):
        if i not in used_f and j not in used_t:
            used_f.add(i)
            used_t.add(j)
    return len(used_t), within, len(used_f)


def _log(*a):
    print(time.strftime("%H:%M:%S"), *a, file=sys.stderr, flush=True)


def job(run, inp, params, u, w, hosts, on, off, means, in_rates, sizes_only=False, ar_method="yule-walker"):
    t_job = time.time()
    in_rate = in_rates[u]
    drop = ast.literal_eval(inp["dropped_channels"]) if inp.get("dropped_channels") else []
    _, rec = cr._open(inp["binary"], np.load(inp["whitening"])["W"], drop)
    fs = rec.get_sampling_frequency()
    wf = int(params.window_s * fs)
    a, b = w * wf, min((w + 1) * wf, rec.get_num_frames())
    m = (on >= a) & (on < b)
    pon, poff = on[m], off[m]
    s0 = a + max(0, int((pon[0] - a) / fs - PAD_S)) * int(fs)
    s1 = min(b, poff[-1] + int(PAD_S * fs))
    n = s1 - s0
    post, c0, o15 = int(POST_MS * 1e-3 * fs), int(CONTROL_MS * 1e-3 * fs), int(ONSET_MS * 1e-3 * fs)
    excl = int(EXCL_MS * 1e-3 * fs)
    bank = cr.Bank.load(run / "carry" / f"bankin_w{w:02d}.npz")
    if u not in set(bank.ids.tolist()) or (u, w) not in means["R"]:
        return [], [], [], []
    X = rec.get_traces(start_frame=s0, end_frame=s1).astype(np.float32)
    groups = np.asarray(rec.get_property("group")).astype(int)
    z = np.load(run / "carry" / f"spikes_w{w:02d}.npz")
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
    other_R = [means["R"][k] for k in means["R"] if k[0] == u and k[1] != w]
    R_lowo = np.mean(other_R, axis=0) if other_R else R
    y = (xd / nd).min(axis=1)
    pk = find_peaks(-y, height=DET_SD, distance=max(1, int(DET_GAP_MS * 1e-3 * fs)))[0] + s0
    mu = (un == u) & (rs != 5)
    fe, ae, re_ = fr[mu], amp[mu], rs[mu]
    kp = nms(fe, ae, REFR)
    f, acc = fe[kp], re_[kp] == 0
    ok = (f - s0 >= EB + PAD) & (f - s0 + EA + PAD <= n) & near(np.sort(pk), f)
    f, acc = f[ok], acc[ok]
    inside = cr.in_intervals(f, pon, poff)
    outside = ~cr.in_intervals(f, pon, poff + excl) & acc
    f = f[inside | outside]
    inside = cr.in_intervals(f, pon, poff)
    S = cp.snippets(xo, f - s0, nbefore=NB + PAD, nafter=NA + PAD)
    A, sh = realign(S, R)
    tf = f + sh
    scale = np.einsum("ntc,tc->n", A, R) / (R ** 2).sum()
    SE = cp.snippets(xo, tf - s0, nbefore=EB, nafter=EA)
    j = np.searchsorted(pon, tf, side="right") - 1
    t_ms = np.where(inside, (tf - pon[np.clip(j, 0, None)]) / fs * 1e3, np.nan)

    def unit_shape(msk):
        M = SE[msk].mean(axis=0)
        return M / ((M[CORE] * R).sum() / (R ** 2).sum()) * TAPER[:, None]

    late, any_in = inside & (t_ms >= ONSET_MS), inside
    shapes = np.zeros_like(SE)
    rows_shape = []
    if outside.sum() >= MIN_OUT:
        shapes[~inside] = unit_shape(~inside)
        src_out = "outside events"
    else:
        shapes[~inside] = np.pad(R, ((EB - NB, EA - NA), (0, 0))) * TAPER[:, None]
        src_out = "R"
    rows_shape.append(dict(donor=u, window=w, bin="outside", events=int((~inside).sum()), shape_from=src_out))
    for name, lo, hi in TBINS:
        bm = inside & (t_ms >= lo) & (t_ms < hi)
        if not bm.any():
            continue
        for src, msk in (("this bin", bm), ("in-pulse from 15 ms", late), ("in-pulse", any_in)):
            if msk.sum() >= MIN_SHAPE:
                shapes[bm] = unit_shape(msk)
                break
        else:
            src = "in-pulse, under 300" if any_in.sum() >= MIN_OUT else "R"
            shapes[bm] = unit_shape(any_in) if any_in.sum() >= MIN_OUT else \
                np.pad(R, ((EB - NB, EA - NA), (0, 0))) * TAPER[:, None]
        rows_shape.append(dict(donor=u, window=w, bin=name, events=int(bm.sum()), shape_from=src))
    sized_sigma = shapes * scale[:, None, None]
    # scales with the noise part of their spread taken out: the noise variance of a scale is that of background
    # stretches of the same traces (random times of the same kind, no fit of the unit within REFR samples) measured
    # the same way
    rngb = np.random.default_rng(20_000 + 100 * w + u)
    cand = np.sort(rngb.integers(s0 + NB + PAD, s1 - NA - PAD, 200_000))
    cand = cand[np.searchsorted(fe, cand + REFR, side="right") - np.searchsorted(fe, cand - REFR, side="left") == 0]
    bg_scale = {}
    for kind_, msk in (("in", cr.in_intervals(cand, pon, poff)), ("out", ~cr.in_intervals(cand, pon, poff + excl))):
        Nb, _ = realign(cp.snippets(xo, cand[msk][:20_000] - s0, nbefore=NB + PAD, nafter=NA + PAD), R)
        bg_scale[kind_] = np.einsum("ntc,tc->n", Nb, R) / (R ** 2).sum()
    shrunk = scale.copy()
    groups_s = [("outside", ~inside, "out")]
    big = [(name, inside & (t_ms >= lo) & (t_ms < hi)) for name, lo, hi in TBINS]
    if all(bm.sum() >= MIN_SHAPE for _, bm in big if bm.any()):
        groups_s += [(name, bm, "in") for name, bm in big if bm.any()]
    else:
        groups_s += [("in-pulse, pooled", inside, "in")]
    for name, msk, bk in groups_s:
        if msk.sum() < 2:
            continue
        sv, vn = float(np.var(scale[msk])), float(np.var(bg_scale[bk]))
        fac = float(np.sqrt(max(sv - vn, 0.0) / sv)) if sv > 0 else 0.0
        shrunk[msk] = scale[msk].mean() + (scale[msk] - scale[msk].mean()) * fac
        rows_shape.append(dict(donor=u, window=w, bin=f"scale, {name}", events=int(msk.sum()), shape_from="shrink",
                               var_scale=sv, var_noise=vn, var_noise_white=float(1.0 / (R ** 2).sum()), factor=fac))
    shrunk_sigma = shapes * shrunk[:, None, None]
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

    def tpl(T, ids, chan):
        return Templates(templates_array=np.ascontiguousarray(T, dtype=np.float32), sampling_frequency=fs, nbefore=NB,
                         is_in_uV=False, channel_ids=chan, unit_ids=np.asarray(ids), probe=None)

    sub_d = rec.frame_slice(a, b).select_channels(np.asarray(rec.channel_ids)[cd])
    fit_d = peelmatch.fit_noise(sub_d, ar_pieces=60, ar_method=ar_method)
    md = peelmatch.PeelMatch(sub_d, tpl(np.stack([R_lowo * nd, twin_sigma * nd]), [0, 1], np.asarray(sub_d.channel_ids)),
                             noise_fit=fit_d, confidence=False).model
    rows_s, rows_h, rows_e, rows_z = [], [], [], []
    for g_h in [g_d] + list(hosts):
        native = g_h == g_d
        ch = np.flatnonzero(groups == g_h)
        if len(ch) != len(cd) or (g_h in hosts and g_h == g_d):
            continue
        xh = X[:, ch]
        nh = nd.astype(np.float32) if native else cp.noise_mad_excised(xh)[0].astype(np.float32)
        gh = np.flatnonzero((bank.group == g_h) & (bank.ids != u))
        ids_h = bank.ids[gh]
        Th = bank.T[gh][:, :, :len(ch)].astype(np.float32)
        sub = sub_d if native else rec.frame_slice(a, b).select_channels(np.asarray(rec.channel_ids)[ch])
        fit = fit_d if native else peelmatch.fit_noise(sub, ar_pieces=60, ar_method=ar_method)
        ranges = peelmatch.spread_pieces([(int(x0 + o15 - a), int(x1 - a)) for x0, x1 in zip(pon, poff)], len(pon), PIECE)
        try:
            fit_in = peelmatch.fit_noise(sub, ar_pieces=ranges, ar_method=ar_method)
            lev_ratio = float(np.min(np.asarray(fit_in[1]) / np.asarray(fit[1])))
        except ValueError:
            fit_in, lev_ratio = None, float("nan")
        degen_in = fit_in is None or lev_ratio < DEGEN
        _log(f"donor {u} window {w} host {g_h + 1}: {len(pon)} pulses, quiet share {np.mean(fit[2]):.3f} window, "
             f"{np.mean(fit_in[2]) if fit_in is not None else float('nan'):.3f} in-pulse, lowest level ratio {lev_ratio:.3g}"
             f"{' (in-pulse fit degenerate, its variants skipped)' if degen_in else ''}, {time.time() - t_job:.0f} s into the job")
        chan = np.asarray(sub.channel_ids)
        mh = peelmatch.PeelMatch(sub, tpl(np.stack([R_lowo * nh, twin_sigma * nh]), [0, 1], chan), noise_fit=fit,
                                 confidence=False).model
        host = "native" if native else f"TT{g_h + 1}"
        mi = None if fit_in is None else peelmatch.PeelMatch(
            sub, tpl(np.stack([R_lowo * nh, twin_sigma * nh]), [0, 1], chan), noise_fit=fit_in, confidence=False).model
        rows_e.append(dict(donor=u, host=host, window=w, energy_R=float(mh.nu[0, mh.J0]),
                           energy_in_pulse=float(mh.nu[1, mh.J0]), energy_R_donor_tetrode=float(md.nu[0, md.J0]),
                           energy_in_pulse_donor_tetrode=float(md.nu[1, md.J0]),
                           energy_R_in_pulse_noise=float(mi.nu[0, mi.J0]) if mi is not None else float("nan"),
                           energy_in_pulse_in_pulse_noise=float(mi.nu[1, mi.J0]) if mi is not None else float("nan"),
                           quiet_share_window=float(np.mean(fit[2])),
                           quiet_share_in_pulse=float(np.mean(fit_in[2])) if fit_in is not None else float("nan"),
                           level_ratio_min=lev_ratio, in_pulse_fit_degenerate=degen_in))
        T1 = np.concatenate([Th, (R_lowo * nh)[None]])
        id1 = np.r_[ids_h, DONOR]
        hosted = [(hu, lowo(int(hu))) for hu in ids_h if int(hu) in in_rates and lowo(int(hu)) is not None]
        T2h = np.concatenate([T1] + [(mm * nh)[None] for _, mm in hosted] + [(twin_sigma * nh)[None]])
        id2h = np.r_[id1, [TWIN + int(hu) for hu, _ in hosted], TWIN + DONOR].astype(np.int64)
        T2d = np.concatenate([T1, (twin_sigma * nh)[None]])
        id2d = np.r_[id1, TWIN + DONOR].astype(np.int64)
        host_rates = np.array([in_rates[int(hu)] for hu, _ in hosted])
        plants = {"native": xh} if native else {"none": xh, "sized": xh + place(n, tf - s0, sized_sigma * nh),
                                                 "shrunk": xh + place(n, tf - s0, shrunk_sigma * nh),
                                                 "real": xh + mask[:, None] * xo * nh}
        if sizes_only:
            # peel's own size of each planted or native event: the donor's R alone, placed at each event's start and
            # refitted, with a flat amplitude prior and no floor, as evidence over energy c / nu
            node = peelmatch.PeelMatch(sub, tpl((R_lowo * nh)[None], [0], chan), noise_fit=fit, confidence=False,
                                       amp_sd=10.0, amp_floor_z=0.0999)
            mod = node.model
            nu, rho = float(mod.nu[0, mod.J0]), float(mod.rho[0])
            ins = inside & (t_ms >= ONSET_MS)
            for kind, tr in plants.items():
                if kind == "none":
                    continue
                o = node.peeler.match(np.ascontiguousarray(tr, dtype=np.float32),
                                      given=(np.zeros(len(tf), np.int32), (tf - s0 - NB).astype(np.int64)))
                st = o["start"] + NB + s0
                c = o["amp"] * (nu + rho) - rho * o["mu"]
                oo = np.argsort(st)
                st, c = st[oo], c[oo]
                ii = np.clip(np.searchsorted(st, tf), 1, max(len(st) - 1, 1))
                jj = np.where(np.abs(st[ii - 1] - tf) <= np.abs(st[np.minimum(ii, len(st) - 1)] - tf), ii - 1,
                              np.minimum(ii, len(st) - 1))
                size = np.where(np.abs(st[jj] - tf) <= NEAR, c[jj] / nu, np.nan)
                for sname, msk in (("15 ms-offset", ins), ("outside", ~inside)):
                    v = size[msk]
                    v = v[np.isfinite(v)]
                    rows_z.append(dict(donor=u, host=host, window=w, kind=kind, span=sname, n=len(v),
                                       sum=float(v.sum()), sum2=float((v ** 2).sum()), placed=len(st), given=len(tf),
                                       above_075=int((v >= 0.75).sum()), above_065=int((v >= 0.65).sum()),
                                       measured_scale_sum=float(scale[msk][np.isfinite(size[msk])].sum())))
            continue
        for kind, tr in plants.items():
            r = NumpyRecording([np.ascontiguousarray(tr, dtype=np.float32)], sampling_frequency=fs, channel_ids=chan)
            t_p = time.time()
            s1p = peel(r, tpl(T1, id1, chan), fit)
            _log(f"donor {u} window {w} host {g_h + 1} {kind} bank: {len(s1p)} fits, {time.time() - t_p:.0f} s")
            f1, u1 = s1p["sample_index"].astype(np.int64) + s0, id1[s1p["cluster_index"]]
            fits = {"peel": (f1, u1)}
            for name, theta_twin, rate_twin, with_host, noise_mode in VARIANTS:
                if noise_mode == "in-pulse" and degen_in:
                    continue
                K = len(id1)
                T2, id2 = (T2h, id2h) if with_host else (T2d, id2d)
                hr = host_rates if with_host else np.zeros(0)
                inp_ = rate_twin == "in-pulse"
                kw = dict(theta_offset=np.r_[np.full(K, THETA), np.full(len(hr), theta_twin), theta_twin],
                          rates=np.r_[np.full(K, RATE), hr if inp_ else np.full(len(hr), RATE), in_rate if inp_ else RATE])
                t_p = time.time()
                s2 = peel(r, tpl(T2, id2, chan), fit_in if noise_mode == "in-pulse" else fit, **kw)
                _log(f"donor {u} window {w} host {g_h + 1} {kind} {name}: {len(s2)} fits, {time.time() - t_p:.0f} s")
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
                    found, within, matched = match_one_to_one(din, tin)
                    rows_s.append(dict(donor=u, host=host, window=w, kind=kind, variant=variant, span=sname,
                                       truth=len(tin), found=found, donor_fits=len(din), donor_fits_near=within,
                                       donor_fits_matched=matched, chance_n=len(rand[sname]),
                                       chance_found=int(near(don, rand[sname]).sum()), seconds=float((en - st).sum() / fs)))
                    inf = cr.in_intervals(ff, st, en)
                    for hu in ids_h:
                        rows_h.append(dict(donor=u, host=host, window=w, kind=kind, variant=variant, span=sname,
                                           unit=int(hu), driven=int(hu) in in_rates,
                                           fits=int((inf & ((uu == hu) | (uu == TWIN + hu))).sum()),
                                           fits_in_pulse_template=int((inf & (uu == TWIN + hu)).sum())))
    _log(f"donor {u} window {w} done in {time.time() - t_job:.0f} s")
    return rows_s, rows_h, (rows_z if sizes_only else rows_e), rows_shape


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("run")
    ap.add_argument("shapes_bulk")
    ap.add_argument("shapes_prefix")
    ap.add_argument("out_prefix")
    ap.add_argument("--windows", default=None)
    ap.add_argument("--jobs", type=int, default=12)
    ap.add_argument("--sizes-only", action="store_true", help="only peel's sizes of the events, to OUT_PREFIX_sizes.csv")
    ap.add_argument("--ar-method", default="yule-walker", choices=["yule-walker", "burg"],
                    help="how peel estimates every noise fit here, the window's and the in-pulse one (peelmatch 0.4.0)")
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
        delayed(job)(run, inp, params, u, w, DONORS[u], on, off, means, in_rates, args.sizes_only, args.ar_method)
        for u, w in jobs)
    if args.sizes_only:
        sz = pd.DataFrame([r for o in out for r in o[2]]).groupby(["donor", "host", "kind", "span"], as_index=False)[
            ["n", "sum", "sum2", "placed", "given", "above_075", "above_065", "measured_scale_sum"]].sum()
        sz["mean"] = sz["sum"] / sz.n
        sz["sd"] = np.sqrt(sz.sum2 / sz.n - sz["mean"] ** 2)
        sz["measured_scale_mean"] = sz.measured_scale_sum / sz.n
        sz["share_above_075"], sz["share_above_065"] = sz.above_075 / sz.n, sz.above_065 / sz.n
        sz.drop(columns=["sum", "sum2", "measured_scale_sum"]).to_csv(f"{args.out_prefix}_sizes.csv", index=False)
        return
    keys = ["donor", "host", "kind", "variant", "span"]
    sc = pd.DataFrame([r for o in out for r in o[0]])
    sc.groupby(keys, as_index=False)[["truth", "found", "donor_fits", "donor_fits_near", "donor_fits_matched", "chance_n",
                                      "chance_found", "seconds"]].sum().to_csv(f"{args.out_prefix}_scores.csv", index=False)
    en_all = pd.DataFrame([r for o in out for r in o[2]])
    bad = en_all.loc[en_all.in_pulse_fit_degenerate, ["donor", "host", "window", "level_ratio_min"]]
    bad.to_csv(f"{args.out_prefix}_degenerate.csv", index=False)
    common = sc.merge(bad[["donor", "host", "window"]], how="left", indicator=True)
    common = common[common._merge == "left_only"].drop(columns="_merge")
    common.groupby(keys, as_index=False)[["truth", "found", "donor_fits", "donor_fits_near", "donor_fits_matched",
                                           "chance_n", "chance_found", "seconds"]].sum().to_csv(
        f"{args.out_prefix}_scores_common.csv", index=False)
    host = pd.DataFrame([r for o in out for r in o[1]])
    host.groupby(keys + ["unit", "driven"], as_index=False)[["fits", "fits_in_pulse_template"]].sum().to_csv(
        f"{args.out_prefix}_host.csv", index=False)
    en = pd.DataFrame([r for o in out for r in o[2]])
    en.groupby(["donor", "host"], as_index=False)[["energy_R", "energy_in_pulse", "energy_R_donor_tetrode",
                                                    "energy_in_pulse_donor_tetrode", "energy_R_in_pulse_noise",
                                                    "energy_in_pulse_in_pulse_noise", "quiet_share_window",
                                                    "quiet_share_in_pulse"]].median().to_csv(
        f"{args.out_prefix}_energy.csv", index=False)
    shp = pd.DataFrame([r for o in out for r in o[3]])
    shp.groupby(["donor", "bin", "shape_from"], as_index=False).agg(
        windows=("window", "size"), events=("events", "sum"), var_scale=("var_scale", "median"),
        var_noise=("var_noise", "median"), var_noise_white=("var_noise_white", "median"),
        factor=("factor", "median")).to_csv(f"{args.out_prefix}_shapes.csv", index=False)


if __name__ == "__main__":
    main()
