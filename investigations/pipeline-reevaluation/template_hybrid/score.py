"""Score a ttm-sort run of the carry bake-off's template hybrid by the SD1 hybrid's rule (../hybrid/score.py:
the lag, the one-to-one match within 10 samples, the best unit b, found and false, split, merged, native and the
reasons for misses are that script's own functions and definitions).

Truth is the bake-off's gt.npz (21 planted templates). Scored time: 0.1 s after the start to 0.1 s before the end
of the hybrid, outside the planted unit's tetrode's bad periods and outside every laser pulse from onset to 100
ms after offset (the SD1 donors' spikes in that span were not planted), for truth and sorted spikes alike.
Spikes are the carry's accepted fits. Also: found for burst tails alone (class 2, 0.6 to 0.85 of full size),
and found and false per window, false there as b's unmatched spikes over the unit's mean planted spikes per
window (defined after a unit stops firing). The variants were fixed on the SD1 hybrid before this one was run.
~/projects/ttm-ws/.venv/bin/python score.py RUN_DIR [--windows A-B]"""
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
from score import SHARE_MERGE, SHARE_SPLIT, TOL, load_carry, match, nearest

GT = "/nvme/neuropixels/tetrode_data/2026-10-20_09-02-12/sortings_seed42_pcafix/carry_bakeoff/v2_aligned"
SESSION = "TTM-003-48H"
N_FRAMES = 648_000_000
WIN = int(1800 * hyb.FS)
EDGE = int(0.1 * hyb.FS)


def scored(frames, ex_s, ex_e, windows):
    m = (frames >= EDGE) & (frames < N_FRAMES - EDGE) & ~hyb.inside(frames, ex_s, ex_e)
    if windows:
        w = frames // WIN
        m &= (w >= windows[0]) & (w <= windows[1])
    return m


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("run")
    ap.add_argument("--windows", default=None)
    a = ap.parse_args()
    windows = tuple(map(int, a.windows.split("-"))) if a.windows else None
    z = np.load(f"{GT}/gt.npz")
    plan = {p["gt"]: p for p in json.load(open(f"{GT}/gt_plan.json"))}
    fr, un, rs, group = load_carry(a.run, windows)
    keys = np.array(sorted(group))
    grp = np.array([group[k] for k in keys])[np.searchsorted(keys, un)]
    rows, wins = [], []
    for g in sorted(set(int(p["group"]) for p in plan.values())):
        ex_s, ex_e = hyb.excluded(SESSION, g, pulses=True)
        units = sorted(u for u, gg in group.items() if gg == g)
        ig = np.flatnonzero(grp == g)
        ig = ig[scored(fr[ig], ex_s, ex_e, windows)]
        fg, ug, rg = fr[ig], un[ig], rs[ig]
        tr = {}
        for u in units:
            m = ug == u
            o = np.argsort(fg[m], kind="stable")
            f, r = fg[m][o], rg[m][o]
            tr[u] = (f[r == 0], f, r)
        P, C = {}, {}
        for k in sorted(k for k, p in plan.items() if int(p["group"]) == g):
            m = (z["unit"] == k) & scored(z["frame"], ex_s, ex_e, windows)
            o = np.argsort(z["frame"][m], kind="stable")
            P[k], C[k] = z["frame"][m][o], z["cls"][m][o]
        Mx = {(p, u): match(P[p], tr[u][0]) for p in P for u in units}
        claimed = {u: np.zeros(len(tr[u][0]), bool) for u in units}
        for (p, u), (_, ok, j) in Mx.items():
            claimed[u][j] = True
        n_win = (windows[1] - windows[0] + 1) if windows else N_FRAMES // WIN
        for p, t in P.items():
            nn = len(t)
            cnt = {u: int(Mx[(p, u)][1].sum()) for u in units}
            b = max(cnt, key=cnt.get) if units else None
            M = cnt.get(b, 0)
            N = len(tr[b][0]) if b is not None else 0
            others = {u: c for u, c in cnt.items() if u != b}
            merged = [f"GT{q}" for q in P if q != p and b is not None and Mx[(q, b)][1].sum() >= SHARE_MERGE * max(N, 1)]
            ok = Mx[(p, b)][1] if b is not None else np.zeros(nn, bool)
            reasons, taken = {}, 0.0
            miss = ~ok
            if b is not None and miss.any() and len(tr[b][1]) > 1:
                j, dd = nearest(t[miss], tr[b][1], Mx[(p, b)][0])
                near = np.abs(dd) <= TOL
                for k in (1, 2, 3, 5):
                    reasons[k] = float((near & (tr[b][2][j] == k)).sum() / nn)
                left = ~near
                hit = np.zeros(left.sum(), bool)
                for u in units:
                    if u != b and len(tr[u][0]) > 1:
                        _, d2 = nearest(t[miss][left], tr[u][0], 0)
                        hit |= np.abs(d2) <= TOL
                taken = float(hit.sum() / nn)
            q = plan[p]
            tails = C[p] == 2
            rows.append(dict(gt=f"GT{p}", tetrode=q["tetrode"], mad=q["trough_mad"], rate=q["rate_hz"], course=q["course"],
                             kind=q["kind"], planted=nn, best=b, found=M / max(nn, 1), false=(N - M) / max(nn, 1),
                             found_tails=float(ok[tails].mean()) if tails.any() else np.nan,
                             split_share=sum(others.values()) / max(nn, 1),
                             split_units=sum(c >= SHARE_SPLIT * nn for c in others.values()), merged=" ".join(merged),
                             native=(1 - claimed[b].mean()) if N else np.nan, rej_snr=reasons.get(1, 0.0),
                             rej_shape=reasons.get(2, 0.0), rej_refr=reasons.get(3, 0.0), taken_other=taken,
                             units_on_tetrode=len(units)))
            if b is not None:
                wt, wb = t // WIN, tr[b][0] // WIN
                matched_b = np.zeros(N, bool)
                matched_b[Mx[(p, b)][2]] = True
                for k in range(windows[0] if windows else 0, (windows[1] + 1) if windows else n_win):
                    sel = wt == k
                    fb = ((wb == k) & ~matched_b).sum()
                    wins.append(dict(gt=f"GT{p}", window=k, found=float(ok[sel].mean()) if sel.any() else np.nan,
                                     false=fb / max(nn / n_win, 1)))
    out = pd.DataFrame(rows)
    pd.set_option("display.width", 250)
    print(out.round(3).to_string(index=False))
    for name, s in (("all", out), ("plain", out[out.kind == "plain"]), ("not similar", out[out.kind != "similar"])):
        print(f"\n{name}: {len(s)} planted units; found median {s.found.median():.3f} (min {s.found.min():.3f}), "
              f"false median {s.false.median():.3f} (max {s.false.max():.3f}); found >= 0.8 with false <= 0.1: "
              f"{int(((s.found >= 0.8) & (s.false <= 0.1)).sum())}; split units {int(s.split_units.sum())}; "
              f"merged {int((s.merged != '').sum())}")
    if wins:
        w = pd.DataFrame(wins)
        print("\nfound per window\n" + w.pivot(index="gt", columns="window", values="found").round(2).to_string())
        print("\nfalse per window (unmatched spikes of b over the unit's mean planted per window)\n"
              + w.pivot(index="gt", columns="window", values="false").round(2).to_string())
        w.to_csv(f"{a.run}/template_score_windows.csv", index=False)
    out.to_csv(f"{a.run}/template_score.csv", index=False)


if __name__ == "__main__":
    main()
