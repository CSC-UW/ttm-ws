"""Whether a sustained responder's spikes inside TTM-003-48H's laser pulses keep the shape of its spikes outside them.

TTM-003-48H's carry (run main) has 1,432 pulses of 207 ms at 1 Hz, in trains of 58 to 60 in 24 windows. For each unit
the carry called a sustained responder in any window, in every pulse window whose bank holds it, on the tetrode's
whitened traces from 120 s before the train to 120 s after it (inside the window), in units of the block's noise sd
per wire:
- events: the unit's fits outside bad periods, any admission reason, with fits within 45 samples (the refractory
  1.5 ms) of the one before joined into one event placed at its largest fit, kept when a negative peak of 4 noise sd
  or more on any wire lies within 10 samples (the matcher fits the unit far more often than it spikes);
- snippets (-30 to +60 samples) of the traces less the other units' accepted fits, with the templates and amplitudes
  the carry matched, so the unit's own extra fits stay part of its spike;
- the reference R in that window: the mean snippet of the unit's accepted lead events outside the pulses (onset to
  offset plus 100 ms) and bad periods. Every snippet is shifted within 2 samples to its largest projection on R.
Sets: events inside pulses, by position in the pulse's train and by time from onset, and the same for those whose
largest fit was accepted; by time from onset, all events inside pulses, with or without the peak; accepted burst-tail
events outside pulses (an accepted fit of the unit within 10 ms before), by that interval; lead events; and events
defined as inside pulses (any reason, with the peak) in control spans as long as the pulse less 15 ms from 500 ms
after onset ("ctrl"), and anywhere outside the exclusion ("out_any"). Per set and bin, pooled over windows (each
event against its own window's R):
- scale: the least-squares scale of R in each snippet (median, quartiles, share under 0.6, peel's default floor);
- cos: cosine of the bin's mean snippet with R (whitened, and in the recording's units), next to the cosine between
  the means of odd and even pulses (alternate events outside pulses) and the same cosine for synthetic events, each
  the real event's scale times R plus a stretch of the same traces (less the other units' accepted fits) at a random
  time of the same kind (inside pulses for the sets inside pulses, outside the exclusion for the others) with no fit
  of the unit within 45 samples, aligned the same way; and the same cosine for the events with no accepted fit of
  another unit within 90 samples, for those with no other 4 sd peak within 90 samples beyond those within 10, and
  for those with no other event of the unit within 90 samples (none of its own spikes overlaps the snippet);
- troughs of the bin's mean on each wire over R's, wires in the order of R's troughs, the same for the synthetic
  events' mean, and the trough-to-peak time and the trough's width at half depth on R's largest wire (recording
  units, cubic spline at 0.1 sample);
- delta: cross-validated over odd and even pulses, the mean energy (noise variance) the bin's own mean explains in an
  event beyond what R scaled explains, both pooled over windows; next to the energy R explains and the same for the
  synthetic events;
- along (inside pulses): per event, its projection on the unit vector of the bin mean's part orthogonal to R over its
  projection on R (median, and spread as interquartile range over 1.349), next to the same for synthetic events of the
  bin mean's shape at the same projection on R, on in-pulse backgrounds (one shape gives the same spread), and for
  the synthetic events of R's.
Intervals: pairs of a unit's events inside one pulse from 15 ms after onset, by lag from 1.5 to 10 ms, with the
first event in each time bin, per pulse, against the shift predictor, pairs between pulse k and pulse k + 1 of the
same train, per pair of pulses; for the events above, whose joining chains fits (share whose fits span more than 45
samples per bin), and for events joined without chaining (largest fit first, every fit within 45 samples of it
joined), inside pulses and in the control spans.
A check recomputes the carry's snr of the units' fits from the residual of every fit.
Coverage: on each tetrode, negative peaks of 4 and of 5 noise sd or more on any wire, at least 0.5 ms apart, from
onset to 15 ms after it, from 15 ms after onset to offset, and in a control span as long starting 500 ms after onset,
by whether a fit of a sustained responder of that tetrode, of another unit, or none lies within 10 samples.
Writes OUT_PREFIX_shape.csv, _windows.csv, _intervals.csv, _counts.csv, _detect.csv and _check.csv, and to --bulk
the per-event features, the bin means, and per unit and window R, the noise sd and the mean of the events inside
pulses from 15 ms after onset (unit_window_means.npz, noise units).
NUMBA_CACHE_DIR=... ~/projects/ttm-ws/.venv/bin/python pulse_shapes.py RUN_DIR OUT_PREFIX --bulk DIR
    [--units 7,29] [--windows 0,3] [--jobs 6]"""
import argparse
import ast
import json
import pathlib
import sys

sys.dont_write_bytecode = True

import numpy as np
import pandas as pd
from joblib import Parallel, delayed
from scipy.interpolate import CubicSpline
from scipy.signal import find_peaks

from ttm import capture as cp
from ttm import carry as cr

ROOT = pathlib.Path(__file__).resolve().parents[2]
NB, NA, PAD = 30, 60, 2
L = NB + NA
CTX_S, EXCL_MS, LEAD_MS, ONSET_MS, CONTROL_MS = 120.0, 100.0, 10.0, 15.0, 500.0
ISO, REFR, NEAR = 90, 45, 10
DET_SDS, EVENT_SD, DET_GAP_MS = (4.0, 5.0), 4.0, 0.5
CAP, MIN_LEAD, MIN_BIN = 2000, 50, 30
POS = [("pos 1", 1, 1), ("pos 2", 2, 2), ("pos 3", 3, 3), ("pos 4-10", 4, 10), ("pos 11+", 11, 10**6)]
TMS = [("0-5 ms", 0, 5), ("5-15 ms", 5, 15), ("15-50 ms", 15, 50), ("50-100 ms", 50, 100), ("100 ms-offset", 100, 1e9)]
ISI = [("tail <3 ms", 0, 3), ("tail 3-5 ms", 3, 5), ("tail 5-10 ms", 5, 10)]
IVL = [(1.5, 2.0), (2.0, 3.0), (3.0, 4.0), (4.0, 6.0), (6.0, 10.0)]
IVL_BINS = [("15 ms-offset", 15, 1e9), ("15-50 ms", 15, 50), ("50-100 ms", 50, 100), ("100 ms-offset", 100, 1e9)]


def realign(S, R):
    """(n, L + 2 PAD, C) snippets to (n, L, C), each at the shift within PAD with the largest projection on R."""
    sc = np.stack([np.einsum("ntc,tc->n", S[:, k:k + L], R) for k in range(2 * PAD + 1)], axis=1)
    k = sc.argmax(axis=1)
    return S[np.arange(len(S))[:, None], k[:, None] + np.arange(L)[None, :]], k - PAD


def nms(frames, amps, d):
    """Indices (sorted) of the fits kept when, largest first, each kept fit removes every other within d samples."""
    taken = np.zeros(len(frames), bool)
    keep = []
    for i in np.argsort(-amps, kind="stable"):
        if taken[i]:
            continue
        keep.append(i)
        taken[np.searchsorted(frames, frames[i] - d, side="left"):np.searchsorted(frames, frames[i] + d, side="right")] = True
    return np.sort(np.array(keep, np.int64))


def count_within(sorted_frames, f, d):
    return np.searchsorted(sorted_frames, f + d, side="right") - np.searchsorted(sorted_frames, f - d, side="left")


def nearest_dist(sorted_frames, f):
    if len(sorted_frames) == 0:
        return np.full(len(f), np.inf)
    i = np.searchsorted(sorted_frames, f)
    lo = np.abs(f - sorted_frames[np.clip(i - 1, 0, len(sorted_frames) - 1)])
    hi = np.abs(sorted_frames[np.clip(i, 0, len(sorted_frames) - 1)] - f)
    return np.minimum(lo, hi).astype(float)


def window_job(run, inp, params, w, units, unit_group, on, off, bad, seed):
    drop = ast.literal_eval(inp["dropped_channels"]) if inp.get("dropped_channels") else []
    rec = cr.open_sorting_recording(inp["binary"], drop)
    W = np.load(inp["whitening"])["W"]
    fs = rec.get_sampling_frequency()
    grp = np.asarray(rec.get_property("group")).astype(int)
    wf = int(params.window_s * fs)
    a, b = w * wf, min((w + 1) * wf, rec.get_num_frames())
    m = (on >= a) & (on < b)
    pon, poff, pid = on[m], off[m], np.flatnonzero(m)
    s0, s1 = max(a, pon[0] - int(CTX_S * fs)), min(b, poff[-1] + int(CTX_S * fs))
    z = np.load(run / "carry" / f"spikes_w{w:02d}.npz")
    bk = np.load(run / "carry" / f"bankin_w{w:02d}.npz")
    ids, bgroup, T, sigma = bk["ids"], bk["group"], bk["T"], bk["sigma"]
    o = np.argsort(ids)
    fr, un, amp, rs, snr = z["frame"], z["unit"], z["a"], z["reason"], z["snr"]
    kk = o[np.searchsorted(ids[o], un)]
    assert np.array_equal(ids[kk], un)
    raw = rec.get_traces(start_frame=s0, end_frame=s1)
    post, lead_fr = int(EXCL_MS * 1e-3 * fs), int(LEAD_MS * 1e-3 * fs)
    rng = np.random.default_rng(seed + w)
    res = {"units": {}, "detect": [], "check": [], "counts": [], "nms": []}
    present = [u for u in units if u in set(ids.tolist())]
    for g in sorted({unit_group[u] for u in present}):
        tu = [u for u in present if unit_group[u] == g]
        ci = np.flatnonzero(grp == g)
        Wg = W[np.ix_(ci, ci)].astype(np.float32)
        x = raw[:, ci].astype(np.float32) @ Wg
        gi = np.flatnonzero(bgroup == g)
        Tg = np.ascontiguousarray(T[gi][:, :, :len(ci)], dtype=np.float32)
        mg = (bgroup[kk] == g) & (fr >= s0 - L) & (fr < s1 + L)
        f_g, k_g, a_g, u_g, r_g = fr[mg], np.searchsorted(gi, kk[mg]), amp[mg], un[mg], rs[mg]
        model = np.zeros_like(x)
        cr.add_spikes(model, f_g - s0, k_g, a_g.astype(np.float32), Tg, NB)
        resid = x - model
        noise = cp.noise_mad_excised(x)[0].astype(np.float32)
        bg = np.array(bad.get(g, []), np.int64).reshape(-1, 2)

        def in_bad(f):
            return cr.in_intervals(f, bg[:, 0], bg[:, 1]) if len(bg) else np.zeros(len(f), bool)

        dist = max(1, int(DET_GAP_MS * 1e-3 * fs))
        y = (x / noise).min(axis=1)
        peaks = {th: find_peaks(-y, height=th, distance=dist)[0] + s0 for th in DET_SDS}
        peaks = {th: pk[~in_bad(pk)] for th, pk in peaks.items()}
        su_g = snr[mg]
        oth_acc = r_g == 0
        for u in tu:
            k_u = int(np.searchsorted(gi, np.flatnonzero(ids == u)[0]))
            mu = u_g == u
            # the carry's snr of the unit's fits, from the residual of every fit
            ok = mu & (f_g - s0 >= NB) & (f_g - s0 + NA <= x.shape[0])
            pl = cp.snippets(resid, f_g[ok] - s0, nbefore=NB, nafter=NA) + a_g[ok, None, None].astype(np.float32) * Tg[k_u][None]
            tn = np.sqrt((Tg[k_u].astype(np.float64) ** 2).sum())
            snr_re = np.einsum("ntc,tc->n", pl, Tg[k_u]) / tn / sigma[gi[k_u]]
            fin = np.isfinite(su_g[ok])
            res["check"].append(dict(window=w, unit=u, n=int(fin.sum()),
                                     max_abs_diff=float(np.abs(snr_re[fin] - su_g[ok][fin]).max()) if fin.any() else np.nan))
            # events: the unit's fits outside bad periods, those within REFR samples of the one before joined, at the largest
            e = np.flatnonzero(mu & (r_g != 5))
            fe, ae, re_ = f_g[e], a_g[e], r_g[e]
            gid = np.cumsum(np.r_[True, np.diff(fe) > REFR]) - 1
            order = np.lexsort((-ae, gid))
            _, first = np.unique(gid[order], return_index=True)
            kept = np.sort(order[first])
            gstart = fe[np.searchsorted(gid, gid[kept])]
            gspan = fe[np.searchsorted(gid, gid[kept], side="right") - 1] - gstart
            n_fits = np.bincount(gid)[gid[kept]]
            acc_any = np.bincount(gid, weights=(re_ == 0).astype(float))[gid[kept]] > 0
            f, au, ru, su = fe[kept], ae[kept], re_[kept], su_g[e][kept]
            ok = (f - s0 >= NB + PAD) & (f - s0 + NA + PAD <= x.shape[0])
            f, au, ru, su, n_fits, acc_any, gstart, gspan = (v[ok] for v in (f, au, ru, su, n_fits, acc_any, gstart, gspan))
            # snippets: the traces less the other units' accepted fits
            oth = ~mu & oth_acc
            mo = np.zeros_like(x)
            cr.add_spikes(mo, f_g[oth] - s0, k_g[oth], a_g[oth].astype(np.float32), Tg, NB)
            xo = x - mo
            S = cp.snippets(xo, f - s0, nbefore=NB + PAD, nafter=NA + PAD) / noise
            confirmed = nearest_dist(peaks[EVENT_SD], f) <= NEAR
            # backgrounds for the synthetic events, from the same traces: random times inside the pulses, and outside
            # the pulse exclusion, with no fit of the unit within REFR samples
            fu_all = f_g[mu]
            cand = rng.integers(NB + PAD + s0, s1 - NA - PAD, 400_000)
            cand = cand[(count_within(fu_all, cand, REFR) == 0) & ~in_bad(cand)]
            c_in = cand[cr.in_intervals(cand, pon, poff)]
            c_out = cand[~cr.in_intervals(cand, pon, poff + post)]
            Nz = {"in": cp.snippets(xo, c_in - s0, nbefore=NB + PAD, nafter=NA + PAD) / noise,
                  "out": cp.snippets(xo, c_out - s0, nbefore=NB + PAD, nafter=NA + PAD) / noise}
            pk4 = peaks[EVENT_SD]
            peak_iso = (count_within(pk4, f, ISO) - count_within(pk4, f, NEAR)) == 0
            o15, c0 = int(ONSET_MS * 1e-3 * fs), int(CONTROL_MS * 1e-3 * fs)
            in_ctrl = cr.in_intervals(f, pon + c0, pon + c0 + (poff - pon - o15))
            fa = fr[(un == u) & (rs == 0)]
            j = np.searchsorted(fa, gstart, side="left") - 1
            isi = np.where(j >= 0, f - fa[np.clip(j, 0, None)], np.inf)
            acc = ru == 0
            lead = acc & (isi > lead_fr)
            excl = cr.in_intervals(f, pon, poff + post)
            inside_p = cr.in_intervals(f, pon, poff)
            badm = in_bad(f)
            n_iso = count_within(np.sort(f_g[oth]), f, ISO)
            n_own = count_within(f, f, ISO) - 1
            d_oth = nearest_dist(np.sort(f_g[~mu]), f)
            s_lead = lead & ~excl & ~badm & confirmed
            s_tail = acc & ~lead & ~excl & ~badm & confirmed
            s_in = inside_p & ~badm & confirmed
            s_in_all = inside_p & ~badm
            s_ctrl = in_ctrl & ~badm & confirmed
            s_out = ~excl & ~badm & confirmed
            fin_p = cr.in_intervals(f_g[mu & (r_g != 5)], pon, poff)
            res["counts"].append(dict(window=w, unit=u, fits_in=int(fin_p.sum()), events_in=int((inside_p & ~badm).sum()),
                                      confirmed_in=int(s_in.sum()), pulse_s=float((poff - pon).sum() / fs),
                                      lead=int(s_lead.sum()), lead_unconfirmed=int((lead & ~excl & ~badm & ~confirmed).sum())))
            # events without chaining, for the interval test: the largest fit first, every fit within REFR samples of
            # it joined, repeated; kept with a 4 sd peak within NEAR samples, outside bad periods
            fn = fe[nms(fe, ae, REFR)]
            fn = fn[(nearest_dist(pk4, fn) <= NEAR) & ~in_bad(fn)]
            for sname, (st, en) in (("in", (pon, poff)), ("ctrl", (pon + c0, pon + c0 + (poff - pon - o15)))):
                j = np.searchsorted(st, fn, side="right") - 1
                mm = (j >= 0) & (fn < en[np.clip(j, 0, None)])
                res["nms"].append(pd.DataFrame(dict(window=w, unit=u, set=sname, pulse=pid[j[mm]],
                                                    t_ms=(fn[mm] - st[j[mm]]) / fs * 1e3)))
            if s_lead.sum() < MIN_LEAD:
                continue
            R0 = S[s_lead, PAD:PAD + L].mean(axis=0)
            Al, _ = realign(S[s_lead], R0)
            R = Al.mean(axis=0)
            jp = np.searchsorted(pon, f, side="right") - 1
            rows, snips, synth = [], {}, {}
            for name, sel in (("in", s_in), ("in_all", s_in_all), ("tail", s_tail), ("lead", s_lead), ("ctrl", s_ctrl),
                              ("out_any", s_out)):
                idx = np.flatnonzero(sel)
                if name in ("tail", "lead", "out_any") and len(idx) > CAP:
                    idx = np.sort(rng.choice(idx, CAP, replace=False))
                if len(idx) == 0:
                    continue
                A, sh = realign(S[idx], R)
                proj = np.einsum("ntc,tc->n", A, R)
                scale = proj / (R ** 2).sum()
                cos = proj / np.sqrt((A ** 2).sum(axis=(1, 2)) * (R ** 2).sum())
                df = pd.DataFrame(dict(window=w, unit=u, group=g, set=name, frame=f[idx], reason=ru[idx],
                                       fit_a=au[idx], snr=su[idx], scale=scale, cos=cos, shift=sh, n_fits=n_fits[idx],
                                       accepted_any=acc_any[idx], isolated=n_iso[idx] == 0, own_isolated=n_own[idx] == 0,
                                       peak_isolated=peak_iso[idx], near_other=d_oth[idx] <= NEAR, span=gspan[idx],
                                       isi_ms=isi[idx] / fs * 1e3))
                if name in ("in", "in_all"):
                    jj = jp[idx]
                    df["pulse"] = pid[jj]
                    df["t_ms"] = (f[idx] - pon[jj]) / fs * 1e3
                    df["pos"] = df.groupby("pulse").cumcount().to_numpy() + 1
                else:
                    df["pulse"], df["t_ms"], df["pos"] = -1, np.nan, 0
                rows.append(df)
                snips[name] = A.astype(np.float32)
                bgk = "in" if name in ("in", "in_all") else "out"
                nz = Nz[bgk][rng.integers(0, len(Nz[bgk]), len(idx))]
                Sy, _ = realign(nz + scale[:, None, None].astype(np.float32) * np.pad(R, ((PAD, PAD), (0, 0)))[None], R)
                synth[name] = Sy.astype(np.float32)
            res["units"][u] = dict(rows=pd.concat(rows, ignore_index=True), snips=snips, synth=synth, R=R.astype(np.float32),
                                   noise=noise, Wg=Wg, group=g,
                                   noise_snips=Nz["in"][rng.integers(0, len(Nz["in"]), min(CAP, len(Nz["in"])))].astype(np.float32))
        # coverage of the tetrode's negative peaks
        tmask = np.isin(u_g, tu)
        o15, c0 = int(ONSET_MS * 1e-3 * fs), int(CONTROL_MS * 1e-3 * fs)
        spans = {"onset 0-15 ms": (pon, pon + o15), "pulse 15 ms-offset": (pon + o15, poff),
                 "control": (pon + c0, pon + c0 + (poff - pon - o15))}
        for th, pk in peaks.items():
            d_t, d_o = nearest_dist(np.sort(f_g[tmask]), pk), nearest_dist(np.sort(f_g[~tmask]), pk)
            cls = np.where(d_t <= NEAR, "sustained", np.where(d_o <= NEAR, "other", "none"))
            for sname, (st, en) in spans.items():
                keep = ~np.array([in_bad(np.arange(s_, e_, 30)).any() for s_, e_ in zip(st, en)])
                st, en = st[keep], en[keep]
                inn = cr.in_intervals(pk, st, en)
                for c in ("sustained", "other", "none"):
                    res["detect"].append(dict(window=w, group=g, tetrode=f"TT{g + 1}", threshold_sd=th, span=sname,
                                              cls=c, n=int((inn & (cls == c)).sum()), seconds=float((en - st).sum() / fs)))
    return res


def interval_rows(u, d, pulse_window, t_min, tbins, **label):
    """Pairs of the unit's events inside one span (pulse or control span), both from t_min ms into it, by lag, with
    the first event in each time bin, per span, against the shift predictor: pairs between span k and span k + 1 of
    the same train with the second later, per pair of spans."""
    d = d[d.t_ms >= t_min]
    byp = {int(k): np.sort(g.t_ms.to_numpy()) for k, g in d.groupby("pulse")}
    pulses = sorted(k for k in range(len(pulse_window)) if pulse_window[k] in set(d.window.unique().tolist()))
    out = []
    for tb, t0, t1 in tbins:
        auto, shift = np.zeros(len(IVL)), np.zeros(len(IVL))
        n_pairs, n_ev = 0, 0
        for k in pulses:
            t = byp.get(k, np.zeros(0))
            first = (t >= t0) & (t < t1)
            n_ev += int(first.sum())
            lag = (t[None, :] - t[first][:, None]).ravel()
            auto += [((lag >= lo) & (lag < hi)).sum() for lo, hi in IVL]
            if k + 1 < len(pulse_window) and pulse_window[k + 1] == pulse_window[k]:
                t2 = byp.get(k + 1, np.zeros(0))
                lag = (t2[None, :] - t[first][:, None]).ravel()
                shift += [((lag >= lo) & (lag < hi)).sum() for lo, hi in IVL]
                n_pairs += 1
        out += [dict(unit=u, **label, tbin=tb, n_events=n_ev, lag_ms=f"{lo}-{hi}", spans=len(pulses),
                     auto_per_span=auto[i] / len(pulses), shift_per_pair=shift[i] / max(n_pairs, 1),
                     ratio=(auto[i] / len(pulses)) / (shift[i] / n_pairs) if shift[i] else np.nan)
                for i, (lo, hi) in enumerate(IVL)]
    return out


def to_plain(M, noise, Wg):
    """A mean in noise units of the whitened traces back to the recording's units."""
    return (M * noise[None]) @ np.linalg.inv(Wg)


def cosine(x, y):
    return float((x * y).sum() / np.sqrt((x * x).sum() * (y * y).sum()))


def waveform_widths(v):
    """Trough-to-peak time and width at half the trough's depth (samples) of one wire's waveform."""
    t = np.arange(len(v))
    tt = np.arange(0, len(v) - 1, 0.1)
    s = CubicSpline(t, v)(tt)
    i = int(np.argmin(s))
    after = s[i:i + 450]
    tp = int(np.argmax(after)) * 0.1
    half = s[i] / 2
    lo = i
    while lo > 0 and s[lo] < half:
        lo -= 1
    hi = i
    while hi < len(s) - 1 and s[hi] < half:
        hi += 1
    return tp, (hi - lo) * 0.1


def spread_along(X, D, Rs, wins):
    """Per snippet, its projection on the unit vector D over its projection on its window's unit-norm R."""
    den = np.array([np.einsum("tc,tc->", x, Rs[w_]) / np.linalg.norm(Rs[w_]) for x, w_ in zip(X, wins)])
    return np.einsum("ntc,tc->n", X, D) / den


def bin_row(unit, setname, binname, rows, A, Sy, Rs, noises, Wgs, Nzs, fs, rng):
    """Measures of one bin; rows its per-spike table, A its aligned snippets, Sy synthetic ones or None."""
    out = dict(unit=unit, set=setname, bin=binname, n=len(rows))
    out.update(scale_median=float(np.median(rows.scale)), scale_q25=float(np.quantile(rows.scale, 0.25)),
               share_scale_below_06=float((rows.scale < 0.6).mean()), share_own_isolated=float(rows.own_isolated.mean()),
               share_span_over_refr=float((rows.span > REFR).mean()),
               scale_q75=float(np.quantile(rows.scale, 0.75)), share_isolated=float(rows.isolated.mean()),
               share_multi_fit=float((rows.n_fits > 1).mean()), share_accepted_any=float(rows.accepted_any.mean()),
               share_near_other=float(rows.near_other.mean()),
               share_shift0=float((rows["shift"] == 0).mean()))
    for r in (0, 1, 2, 3):
        out[f"share_reason{r}"] = float((rows.reason == r).mean())
    wins = rows.window.to_numpy()
    uw, nw = np.unique(wins, return_counts=True)
    Rb = sum(n * Rs[w_] for w_, n in zip(uw, nw)) / len(rows)
    M = A.mean(axis=0)
    out["cos"] = cosine(M, Rb)
    if setname in ("in", "in_all"):
        par = rows.pulse.to_numpy() % 2
    else:
        par = np.arange(len(rows)) % 2
    if min((par == 0).sum(), (par == 1).sum()) >= 5:
        out["cos_halves"] = cosine(A[par == 0].mean(0), A[par == 1].mean(0))
    iso = rows.isolated.to_numpy()
    if iso.sum() >= MIN_BIN:
        uwi, nwi = np.unique(wins[iso], return_counts=True)
        out["cos_isolated"] = cosine(A[iso].mean(0), sum(n * Rs[w_] for w_, n in zip(uwi, nwi)) / iso.sum())
    piso = rows.peak_isolated.to_numpy()
    if piso.sum() >= MIN_BIN:
        uwp, nwp = np.unique(wins[piso], return_counts=True)
        out["cos_peak_isolated"] = cosine(A[piso].mean(0), sum(n * Rs[w_] for w_, n in zip(uwp, nwp)) / piso.sum())
        out["share_peak_isolated"] = float(piso.mean())
    own = rows.own_isolated.to_numpy()
    if own.sum() >= MIN_BIN:
        uwo, nwo = np.unique(wins[own], return_counts=True)
        out["cos_own_isolated"] = cosine(A[own].mean(0), sum(n * Rs[w_] for w_, n in zip(uwo, nwo)) / own.sum())
        out["scale_median_own_isolated"] = float(np.median(rows.scale[own]))
    Mp = sum(to_plain(A[wins == w_].mean(0), noises[w_], Wgs[w_]) * n for w_, n in zip(uw, nw)) / len(rows)
    Rp = sum(to_plain(Rs[w_], noises[w_], Wgs[w_]) * n for w_, n in zip(uw, nw)) / len(rows)
    out["cos_plain"] = cosine(Mp, Rp)
    tM, tR = Mp.min(axis=0), Rp.min(axis=0)
    order = np.argsort(tR)
    for i, c in enumerate(order):
        out[f"trough_ratio_w{i + 1}"] = float(tM[c] / tR[c])
    c0 = order[0]
    tpM, fwM = waveform_widths(Mp[:, c0])
    tpR, fwR = waveform_widths(Rp[:, c0])
    out.update(trough_to_peak_ms=tpM / fs * 1e3, trough_to_peak_ref_ms=tpR / fs * 1e3,
               half_width_ms=fwM / fs * 1e3, half_width_ref_ms=fwR / fs * 1e3)

    def delta(X):
        if min((par == 0).sum(), (par == 1).sum()) < 5:
            return np.nan, np.nan
        e2 = (X ** 2).sum(axis=(1, 2))
        rR = e2 - np.einsum("ntc,tc->n", X, Rb) ** 2 / (Rb ** 2).sum()
        dl = np.empty(len(X))
        for p in (0, 1):
            I = X[par != p].mean(0)
            s = par == p
            rI = e2[s] - np.einsum("ntc,tc->n", X[s], I) ** 2 / (I ** 2).sum()
            dl[s] = rR[s] - rI
        return float(dl.mean()), float((e2 - rR).mean())

    out["delta"], out["energy_R"] = delta(A)
    if Sy is not None:
        out["cos_synth"] = cosine(Sy.mean(0), Rb)
        Sp = sum(to_plain(Sy[wins == w_].mean(0), noises[w_], Wgs[w_]) * n for w_, n in zip(uw, nw)) / len(rows)
        tS = Sp.min(axis=0)
        for i, c in enumerate(order):
            out[f"trough_ratio_synth_w{i + 1}"] = float(tS[c] / tR[c])
        out["cos_halves_synth"] = (cosine(Sy[par == 0].mean(0), Sy[par == 1].mean(0))
                                   if min((par == 0).sum(), (par == 1).sum()) >= 5 else np.nan)
        out["delta_synth"], out["energy_R_synth"] = delta(Sy)
    if setname in ("in", "in_all"):
        # one shape or several: the spread of each event along the bin mean's part orthogonal to R, against
        # synthetic events of the bin mean's shape at the same projection on R
        D = M - (M * Rb).sum() / (Rb ** 2).sum() * Rb
        D /= np.linalg.norm(D)
        k = (Rb ** 2).sum() / (M * Rb).sum()
        Mpad = np.pad(M, ((PAD, PAD), (0, 0)))
        sc = rows.scale.to_numpy()
        SyM = np.empty_like(A)
        for w_ in uw:
            ii = np.flatnonzero(wins == w_)
            nz = Nzs[w_][rng.integers(0, len(Nzs[w_]), len(ii))]
            SyM[ii], _ = realign(nz + (sc[ii] * k)[:, None, None].astype(np.float32) * Mpad[None], Rs[w_])
        t_r, t_m = spread_along(A, D, Rs, wins), spread_along(SyM, D, Rs, wins)
        out.update(along_mean=float(np.median(t_r)), along_sd=float(np.subtract(*np.quantile(t_r, [0.75, 0.25])) / 1.349),
                   along_mean_synthM=float(np.median(t_m)),
                   along_sd_synthM=float(np.subtract(*np.quantile(t_m, [0.75, 0.25])) / 1.349))
        if Sy is not None:
            t_s = spread_along(Sy, D, Rs, wins)
            out.update(along_mean_synth=float(np.median(t_s)),
                       along_sd_synth=float(np.subtract(*np.quantile(t_s, [0.75, 0.25])) / 1.349))
    return out, Mp, Rp


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("run")
    ap.add_argument("out_prefix")
    ap.add_argument("--bulk", required=True)
    ap.add_argument("--units", default=None)
    ap.add_argument("--windows", default=None)
    ap.add_argument("--jobs", type=int, default=6)
    ap.add_argument("--seed", type=int, default=0)
    args = ap.parse_args()
    run = pathlib.Path(args.run)
    bulk = pathlib.Path(args.bulk)
    bulk.mkdir(parents=True, exist_ok=True)
    cpj = json.load(open(run / "carry_params.json"))
    inp = cpj["inputs"]
    params = cr.CarryParams(**{k: v for k, v in cpj["params"].items() if k in cr.CarryParams.__dataclass_fields__})
    rec = cr.open_sorting_recording(inp["binary"])
    fs = rec.get_sampling_frequency()
    pulses = pathlib.Path(inp["pulses"])
    on, off = cr.read_pulses(pulses if pulses.is_absolute() else ROOT / pulses, fs)
    bad = cr.read_bad_periods(inp["bad_periods"], fs)
    wf = int(params.window_s * fs)
    pwins = sorted(set((on // wf).tolist()))
    if args.windows:
        pwins = [w for w in pwins if w in {int(v) for v in args.windows.split(",")}]
    sus, unit_group = {}, {}
    for f in sorted((run / "carry").glob("bank_w*.npz")):
        bk = np.load(f)
        for u in bk["sustained"]:
            sus[int(u)] = sus.get(int(u), 0) + 1
            unit_group[int(u)] = int(bk["group"][np.flatnonzero(bk["ids"] == u)[0]])
    units = sorted(sus) if not args.units else [int(v) for v in args.units.split(",")]
    print(f"windows {pwins}; units {[(u, f'TT{unit_group[u] + 1}', sus.get(u, 0)) for u in units]}", flush=True)
    out = Parallel(n_jobs=args.jobs, verbose=5)(
        delayed(window_job)(run, inp, params, w, units, unit_group, on, off, bad, args.seed) for w in pwins)

    pd.DataFrame([c for r in out for c in r["check"]]).to_csv(f"{args.out_prefix}_check.csv", index=False)
    pd.DataFrame([c for r in out for c in r["counts"]]).to_csv(f"{args.out_prefix}_counts.csv", index=False)
    det = pd.DataFrame([d for r in out for d in r["detect"]])
    dsum = det.groupby(["tetrode", "threshold_sd", "span", "cls"], as_index=False)[["n", "seconds"]].sum()
    dsum["rate_hz"] = dsum.n / dsum.seconds
    dsum.to_csv(f"{args.out_prefix}_detect.csv", index=False)
    rows_all, means, win_rows, uw_means, ivl_rows = [], {}, [], {}, []
    pulse_window = on // wf
    for u in units:
        parts = [r["units"][u] for r in out if u in r["units"]]
        if not parts:
            continue
        sp = pd.concat([p["rows"] for p in parts], ignore_index=True)
        Rs = {int(p["rows"].window.iloc[0]): p["R"] for p in parts}
        noises = {int(p["rows"].window.iloc[0]): p["noise"] for p in parts}
        Wgs = {int(p["rows"].window.iloc[0]): p["Wg"] for p in parts}
        Nzs = {int(p["rows"].window.iloc[0]): p["noise_snips"] for p in parts}
        sets = ("in", "in_all", "tail", "lead", "ctrl", "out_any")
        sn = {k: np.concatenate([p["snips"][k] for p in parts if k in p["snips"]]) for k in sets
              if any(k in p["snips"] for p in parts)}
        sy = {k: np.concatenate([p["synth"][k] for p in parts if k in p["synth"]]) for k in sets
              if any(k in p["synth"] for p in parts)}
        rng = np.random.default_rng(args.seed + u)
        sp.to_parquet(bulk / f"spikes_u{u}.parquet")
        for k in sn:
            d = sp[sp.set == k].reset_index(drop=True)
            assert len(d) == len(sn[k])
            if k == "in":
                specs = ([(b, (d.pos >= lo) & (d.pos <= hi)) for b, lo, hi in POS]
                         + [(b, (d.t_ms >= lo) & (d.t_ms < hi)) for b, lo, hi in TMS]
                         + [(b + ", accepted", (d.pos >= lo) & (d.pos <= hi) & (d.reason == 0)) for b, lo, hi in POS])
            elif k == "in_all":
                specs = [(b, (d.t_ms >= lo) & (d.t_ms < hi)) for b, lo, hi in TMS]
            elif k == "tail":
                specs = [(b, (d.isi_ms >= lo) & (d.isi_ms < hi)) for b, lo, hi in ISI]
            else:
                specs = [(k, np.ones(len(d), bool))]
            for b, msk in specs:
                msk = np.asarray(msk)
                if msk.sum() < MIN_BIN:
                    continue
                row, Mp, Rp = bin_row(u, k, b, d[msk], sn[k][msk], sy[k][msk] if k in sy else None, Rs, noises, Wgs, Nzs,
                                      fs, rng)
                row["tetrode"] = f"TT{parts[0]['group'] + 1}"
                row["windows_sustained"] = sus.get(u, 0)
                rows_all.append(row)
                means[f"u{u}|{k}|{b}|M"], means[f"u{u}|{k}|{b}|R"] = Mp, Rp
        for w_ in Rs:
            uw_means[f"u{u}|w{w_}|R"], uw_means[f"u{u}|w{w_}|noise"] = Rs[w_], noises[w_]
        if "in" in sn:
            d = sp[sp.set == "in"].reset_index(drop=True)
            ivl_rows += interval_rows(u, d, pulse_window, ONSET_MS, IVL_BINS, events="chained", set="in")
            for w_ in sorted(d.window.unique()):
                late = ((d.window == w_) & (d.t_ms >= 15)).to_numpy()
                if late.sum():
                    uw_means[f"u{u}|w{w_}|M15"] = sn["in"][late].mean(axis=0)
                    uw_means[f"u{u}|w{w_}|n15"] = np.array(late.sum())
            for w_ in sorted(d.window.unique()):
                msk = ((d.window == w_) & (d.pos >= 4)).to_numpy()
                if msk.sum() < MIN_BIN:
                    continue
                win_rows.append(dict(unit=u, window=int(w_), n=int(msk.sum()), scale_median=float(d.scale[msk].median()),
                                     cos=cosine(sn["in"][msk].mean(0), Rs[int(w_)]),
                                     n_lead=int(((sp.window == w_) & (sp.set == "lead")).sum())))
        print(f"unit {u}: {len(sp):,} spikes", flush=True)
    pd.DataFrame(rows_all).to_csv(f"{args.out_prefix}_shape.csv", index=False)
    pd.DataFrame(win_rows).to_csv(f"{args.out_prefix}_windows.csv", index=False)
    nmsd = pd.concat([d for r in out for d in r["nms"]], ignore_index=True)
    for u in units:
        for st in ("in", "ctrl"):
            d = nmsd[(nmsd.unit == u) & (nmsd.set == st)]
            if len(d):
                ivl_rows += interval_rows(u, d, pulse_window, ONSET_MS if st == "in" else 0.0,
                                          IVL_BINS if st == "in" else [("control span", 0, 1e9)], events="nms", set=st)
    pd.DataFrame(ivl_rows).to_csv(f"{args.out_prefix}_intervals.csv", index=False)
    np.savez(bulk / "bin_means.npz", **means)
    np.savez(bulk / "unit_window_means.npz", **uw_means)


if __name__ == "__main__":
    main()
