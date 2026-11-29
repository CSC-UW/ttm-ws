"""Laser pulses on the carry bake-off's template hybrid: what a run finds of the three driven units' in-pulse
trains, and the spikes it puts in pulses that are not there.

GT6, GT13 and GT16 fire in most delivered pulses: from 3.5 to 8 ms after onset, a spike every 7 ms (at least
4 ms) until offset, the first three at 1.0, 0.85 and 0.7 of full size (class 3), the rest at 0.5 (sd 0.06,
class 4), all copies of the unit's template. The other planted units are silent from 5 ms after onset to 60 ms
after offset. Pulses are the carry's own table (carry_params.json); spans are onset to offset plus 5 ms, the
pulse rule's span. Every span overlapping the tetrode's bad periods is left out for that tetrode.

Per driven unit, b is its best unit outside pulses (template_score.csv of the run, or of --best-from RUN for an
admission replay of it). Found: planted spikes in the spans with an accepted spike of b, one to one within 10
samples at the best lag (../hybrid/score.py's match), for class 3 and class 4. For class 4 spikes b missed:
the share b fitted and rejected (by reason), the share with no fit of b within 10 samples, and the share another
unit took. False in pulses: b's accepted spikes in the spans that match none of the unit's planted spikes, per
planted in-pulse spike. Silent units: accepted spikes of their best units from 5 ms after onset to 60 ms after
offset, in Hz per unit (all false). Real units (units best for no planted unit, 0.5 Hz or more outside pulses):
rate from 10 ms after onset to offset over rate outside onset to offset plus 100 ms.
~/projects/ttm-ws/.venv/bin/python score_pulses.py RUN_DIR [--best-from RUN_DIR] [--tag NAME]"""
import argparse
import json
import os
import sys

sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "hybrid"))

import numpy as np
import pandas as pd

import hyb
from score import TOL, load_carry, match, nearest

GT = "/nvme/neuropixels/tetrode_data/2026-10-20_09-02-12/sortings_seed42_pcafix/carry_bakeoff/v2_aligned"
SESSION = "TTM-003-48H"
N_FRAMES = 648_000_000
FS = hyb.FS
MS = FS / 1000


def spans_ok(on, end, bad_s, bad_e):
    """Spans [on, end) that overlap no bad interval."""
    if len(bad_s) == 0:
        return np.ones(len(on), bool)
    i = np.searchsorted(bad_s, end, side="left") - 1
    return ~((i >= 0) & (bad_e[np.clip(i, 0, None)] > on))


def inside(frames, s, e):
    i = np.searchsorted(s, frames, side="right") - 1
    return (i >= 0) & (frames < e[np.clip(i, 0, None)])


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("run")
    ap.add_argument("--best-from", default=None)
    ap.add_argument("--tag", default=None)
    a = ap.parse_args()
    tag = a.tag or os.path.basename(a.run.rstrip("/"))
    src = a.best_from or a.run
    best = pd.read_csv(f"{src}/template_score.csv").set_index("gt")["best"]
    cp_ = json.load(open(f"{src}/carry_params.json"))
    ppath = cp_["inputs"]["pulses"]
    ppath = ppath if os.path.isabs(ppath) else f"{hyb.TTM_WS}/{ppath}"
    p = pd.read_csv(ppath).sort_values("onset_s")
    on = (p.onset_s.to_numpy() * FS).astype(np.int64)
    off = (p.offset_s.to_numpy() * FS).astype(np.int64)
    keep = (on >= int(0.1 * FS)) & (off + 100 * MS < N_FRAMES - int(0.1 * FS))
    on, off = on[keep], off[keep]
    z = np.load(f"{GT}/gt.npz")
    plan = {q["gt"]: q for q in json.load(open(f"{GT}/gt_plan.json"))}
    driven = sorted(k for k, q in plan.items() if q["kind"] == "driven")
    fr, un, rs, group = load_carry(a.run, None)
    o = np.argsort(fr, kind="stable")
    fr, un, rs = fr[o], un[o], rs[o]
    acc = rs == 0
    bestu = {int(str(k)[2:]): int(v) for k, v in best.items() if pd.notna(v)}
    rows = []
    for k in driven:
        g = int(plan[k]["group"])
        bs, be = hyb.excluded(SESSION, g, pulses=False)
        ok = spans_ok(on, off + int(5 * MS), bs, be)
        s0, s1 = on[ok], off[ok] + int(5 * MS)
        mk = z["unit"] == k
        oo = np.argsort(z["frame"][mk], kind="stable")
        t_all, c_all = z["frame"][mk][oo], z["cls"][mk][oo]
        m = inside(t_all, s0, s1)
        t, c = t_all[m], c_all[m]
        stray = int((np.isin(c_all, [3, 4]) & ~inside(t_all, on, off + int(5 * MS))).sum())
        b = bestu.get(k)
        units = [u for u, gg in group.items() if gg == g]
        sb = fr[acc & (un == b)]
        sb_in = sb[inside(sb, s0, s1)]
        lag, hit, j = match(t, sb_in)
        row = dict(run=tag, gt=f"GT{k}", tetrode=plan[k]["tetrode"], mad=plan[k]["trough_mad"], best=b,
                   pulses=int(ok.sum()), planted_first=int((c == 3).sum()), planted_half=int((c == 4).sum()),
                   in_pulse_spikes_outside_spans=stray,
                   found_first=float(hit[c == 3].mean()) if (c == 3).any() else np.nan,
                   found_half=float(hit[c == 4].mean()) if (c == 4).any() else np.nan,
                   false_in_pulse=float((len(sb_in) - hit.sum()) / max(len(t), 1)))
        miss = (~hit) & (c == 4)
        nh = max(int((c == 4).sum()), 1)
        fb = fr[un == b]
        rb = rs[un == b]
        if miss.any() and len(fb) > 1:
            jj, dd = nearest(t[miss], fb, lag)
            near = np.abs(dd) <= TOL
            for r in (1, 2, 3, 5):
                row[f"half_rej_{r}"] = float((near & (rb[jj] == r)).sum() / nh)
            row["half_no_fit"] = float((~near).sum() / nh)
            taken = np.zeros(miss.sum(), bool)
            for u in units:
                if u == b:
                    continue
                su = fr[acc & (un == u)]
                if len(su) > 1:
                    _, d2 = nearest(t[miss], su, 0)
                    taken |= np.abs(d2) <= TOL
            row["half_taken_other"] = float(taken.sum() / nh)
        rows.append(row)
    out = pd.DataFrame(rows)

    sil_rows = []
    for k, q in plan.items():
        if q["kind"] == "driven" or k not in bestu:
            continue
        g = int(q["group"])
        bs, be = hyb.excluded(SESSION, g, pulses=False)
        s0, s1 = on + int(5 * MS), off + int(60 * MS)
        ok = spans_ok(s0, s1, bs, be)
        s0, s1 = s0[ok], s1[ok]
        sb = fr[acc & (un == bestu[k])]
        sil_rows.append(dict(gt=f"GT{k}", best=bestu[k], hz=inside(sb, s0, s1).sum() / ((s1 - s0).sum() / FS)))
    sil = pd.DataFrame(sil_rows)

    real = sorted(set(group) - set(bestu.values()))
    s0, s1 = on + int(10 * MS), off
    in_s = (s1 - s0).sum() / FS
    ex0, ex1 = on, off + int(100 * MS)
    out_s = N_FRAMES / FS - (ex1 - ex0).sum() / FS
    ratios = {}
    for u in real:
        f = fr[acc & (un == u)]
        rout = (~inside(f, ex0, ex1)).sum() / out_s
        if rout >= 0.5:
            ratios[u] = (inside(f, s0, s1).sum() / in_s) / rout
    rat = pd.Series(ratios)

    pd.set_option("display.width", 250)
    print(f"{tag}: {len(on)} pulses in the hybrid")
    print(out.round(3).to_string(index=False))
    print(f"\nsilent planted units, accepted spikes of their best units 5 ms after onset to 60 ms after offset: "
          f"mean {sil.hz.mean():.2f} Hz per unit, max {sil.hz.max():.2f} ({sil.loc[sil.hz.idxmax(), 'gt']}), "
          f"{len(sil)} units")
    print(f"real units ({len(rat)} at 0.5 Hz or more outside pulses): in-pulse over outside rate, median "
          f"{rat.median():.2f}; over 1.5: " + ", ".join(f"{u} ({v:.2f})" for u, v in rat[rat > 1.5].items()))
    out.to_csv(f"{a.run}/pulse_score.csv", index=False)
    sil.assign(run=tag).to_csv(f"{a.run}/pulse_score_silent.csv", index=False)
    rat.rename("in_out").rename_axis("unit").reset_index().assign(run=tag).to_csv(f"{a.run}/pulse_score_real.csv",
                                                                                  index=False)


if __name__ == "__main__":
    main()
