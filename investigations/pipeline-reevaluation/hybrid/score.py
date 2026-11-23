"""Score a ttm-sort run of the hybrid against the planted trains, by the rule in README.md (fixed before any run
was scored).

Scored time: frames from 0.1 s after the start to 0.1 s before the end of the hybrid, in the carry windows
given (all by default), outside the target tetrode's bad periods. Spikes are the carry's accepted fits
(reason 0); its other fits only explain misses.

For a planted unit u and a sorted unit s on u's target tetrode: the lag (-15 to 15 samples) at which most
planted spikes have a spike of s within 3 samples, then M(u, s) = planted spikes with a spike of s within 10
samples of that lag, one to one (spikes of one unit are at least 1.5 ms apart on both sides). b(u) is the
sorted unit with the largest M. Reported per planted unit, with n its planted spikes and N the spikes of b:
found M(u, b) / n; false (N - M(u, b)) / n; split, the share of u's spikes found by other units, and how many
of them hold 5 % or more; merged, other planted units holding 5 % or more of b's spikes; native, b's share
matching no planted unit; for u's spikes b missed, the share b fitted and rejected (by reason) and the share
another unit took. A look-alike pair is kept apart when b differs and each holds under 20 % of the other's.

Held-out donors and tetrodes are scored only with --held.
~/projects/ttm-ws/.venv/bin/python score.py RUN_DIR BINARY_DIR [--windows A-B] [--baseline RUN_DIR] [--held]"""
import argparse
import glob
import json
import os
import sys

sys.dont_write_bytecode = True

import numpy as np
import pandas as pd

import hyb

EDGE = int(0.1 * hyb.FS)
TOL, SEARCH, COARSE = 10, 15, 3
SHARE_SPLIT, SHARE_MERGE, SHARE_CONTROL = 0.05, 0.05, 0.20


def load_carry(run, windows):
    fr, un, rs = [], [], []
    group = {}
    files = sorted(glob.glob(f"{run}/carry/spikes_w*.npz"))
    for f in files:
        w = int(os.path.basename(f)[8:10])
        if windows and not (windows[0] <= w <= windows[1]):
            continue
        z = np.load(f)
        fr.append(z["frame"]); un.append(z["unit"]); rs.append(z["reason"])
        for bf in (f"{run}/carry/bankin_w{w:02d}.npz", f"{run}/carry/bank_w{w:02d}.npz"):
            if os.path.exists(bf):
                b = np.load(bf)
                group.update(dict(zip(b["ids"].tolist(), b["group"].tolist())))
    return np.concatenate(fr), np.concatenate(un), np.concatenate(rs), group


def nearest(t, s, shift):
    i = np.clip(np.searchsorted(s, t + shift), 1, len(s) - 1)
    left, right = s[i - 1], s[i]
    j = np.where(np.abs(left - (t + shift)) <= np.abs(right - (t + shift)), i - 1, i)
    return j, s[j] - (t + shift)


def match(t, s):
    """lag, mask over t of matched planted spikes, indices into s of their partners."""
    if len(t) == 0 or len(s) < 2:
        return 0, np.zeros(len(t), bool), np.zeros(0, np.int64)
    _, d = nearest(t, s, 0)
    d = d[np.abs(d) <= SEARCH + COARSE]
    lags = np.arange(-SEARCH, SEARCH + 1)
    lag = int(lags[np.argmax([(np.abs(d - L) <= COARSE).sum() for L in lags])]) if len(d) else 0
    j, dd = nearest(t, s, lag)
    ok = np.abs(dd) <= TOL
    # one to one: a sorted spike claimed twice keeps its closest planted spike
    idx = np.flatnonzero(ok)
    o = np.lexsort((np.abs(dd[idx]), j[idx]))
    dup = np.zeros(len(idx), bool)
    dup[o[1:]] = j[idx][o[1:]] == j[idx][o[:-1]]
    ok[idx[dup]] = False
    return lag, ok, j[ok]


def scored(frames, n, ex_s, ex_e, windows):
    m = (frames >= EDGE) & (frames < n - EDGE) & ~hyb.inside(frames, ex_s, ex_e)
    if windows:
        w = frames // int(1800 * hyb.FS)
        m &= (w >= windows[0]) & (w <= windows[1])
    return m


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("run")
    ap.add_argument("binary_dir", help="OUT/<name> holding hybrid.json")
    ap.add_argument("--windows", default=None)
    ap.add_argument("--baseline", default=None, help="a run of the same recording without donors")
    ap.add_argument("--held", action="store_true")
    a = ap.parse_args()
    windows = tuple(map(int, a.windows.split("-"))) if a.windows else None
    info = json.load(open(f"{a.binary_dir}/hybrid.json"))
    n = int(round(info["seconds"] * hyb.FS))
    d = pd.read_csv(f"{hyb.HERE}/donors.csv")
    if not a.held:
        d = d[d.split == "dev"]
    fr, un, rs, group = load_carry(a.run, windows)
    acc = rs == 0
    truth = {r["name"]: np.load(f"{hyb.OUT}/donors/{r['name']}.npz")["truth"] for _, r in d.iterrows()}
    rows, wins = [], []
    best_of, cnts, nplant = {}, {}, {}
    for g in sorted(d.target_group.unique()):
        ex_s, ex_e = hyb.excluded(hyb.TARGET, int(g), pulses=False)
        units = sorted(u for u, gg in group.items() if gg == g)
        tr = {}
        for u in units:
            m = (un == u) & scored(fr, n, ex_s, ex_e, windows)
            tr[u] = (np.sort(fr[m & acc]), np.sort(fr[m]), rs[m][np.argsort(fr[m], kind="stable")])
        planted = d[d.target_group == g]
        P = {r["name"]: np.sort(truth[r["name"]][scored(truth[r["name"]], n, ex_s, ex_e, windows)]) for _, r in planted.iterrows()}
        Mx = {(p, u): match(P[p], tr[u][0]) for p in P for u in units}
        claimed = {u: np.zeros(len(tr[u][0]), bool) for u in units}
        for (p, u), (_, ok, j) in Mx.items():
            claimed[u][j] = True
        for _, r in planted.iterrows():
            p = r["name"]
            t = P[p]
            nn = len(t)
            cnt = {u: int(Mx[(p, u)][1].sum()) for u in units}
            b = max(cnt, key=cnt.get) if units else None
            M = cnt.get(b, 0)
            N = len(tr[b][0]) if b is not None else 0
            others = {u: c for u, c in cnt.items() if u != b}
            merged = [q for q in P if q != p and b is not None and Mx[(q, b)][1].sum() >= SHARE_MERGE * max(N, 1)]
            native = (1 - claimed[b].mean()) if N else np.nan
            miss = ~Mx[(p, b)][1] if b is not None else np.ones(nn, bool)
            reasons = {}
            taken = 0.0
            if b is not None and miss.any():
                lag = Mx[(p, b)][0]
                allf, allr = tr[b][1], tr[b][2]
                if len(allf) > 1:
                    j, dd = nearest(t[miss], allf, lag)
                    near = np.abs(dd) <= TOL
                    for k in (1, 2, 3, 5):
                        reasons[k] = float((near & (allr[j] == k)).sum() / nn)
                    left = ~near
                else:
                    left = np.ones(miss.sum(), bool)
                hit = np.zeros(left.sum(), bool)
                for u in units:
                    if u != b and len(tr[u][0]) > 1:
                        _, dd2 = nearest(t[miss][left], tr[u][0], 0)
                        hit |= np.abs(dd2) <= TOL
                taken = float(hit.sum() / nn)
            best_of[p], cnts[p], nplant[p] = b, cnt, nn
            rows.append(dict(name=p, split=r.split, role=r.role, target=int(g), donor=f"{r.session[8:]}:{r.unit}",
                             donor_snr=round(r.snr, 2), planted=nn, best=b, lag=Mx[(p, b)][0] if b is not None else 0,
                             found=M / max(nn, 1), false=(N - M) / max(nn, 1), split_share=sum(others.values()) / max(nn, 1),
                             split_units=sum(c >= SHARE_SPLIT * nn for c in others.values()), merged=" ".join(merged),
                             native=native, rej_snr=reasons.get(1, 0.0), rej_shape=reasons.get(2, 0.0),
                             rej_refr=reasons.get(3, 0.0), rej_bad=reasons.get(5, 0.0), taken_other=taken,
                             units_on_tetrode=len(units)))
            if b is not None:
                w = t // int(1800 * hyb.FS)
                ok = Mx[(p, b)][1]
                for k in np.unique(w):
                    wins.append(dict(name=p, window=int(k), found=float(ok[w == k].mean())))
    out = pd.DataFrame(rows)
    pd.set_option("display.width", 250)
    print(out.round(3).to_string(index=False))
    for split in out.split.unique():
        s = out[out.split == split]
        print(f"\n{split}: {len(s)} planted units; found median {s.found.median():.3f} (min {s.found.min():.3f}), "
              f"false median {s.false.median():.3f} (max {s.false.max():.3f}); found >= 0.8 with false <= 0.1: "
              f"{int(((s.found >= 0.8) & (s.false <= 0.1)).sum())}; split units {int(s.split_units.sum())}; merged {int((s.merged != '').sum())}")
        for g in s[s.role == "control"].target.unique():
            c = s[(s.role == "control") & (s.target == g)]
            p, q = c.name.tolist()
            bp, bq = best_of[p], best_of[q]
            kept = (bp != bq and cnts[q].get(bp, 0) < SHARE_CONTROL * nplant[q]
                    and cnts[p].get(bq, 0) < SHARE_CONTROL * nplant[p])
            print(f"  look-alike pair on tetrode {g} ({p}, {q}): best units {bp}, {bq}; kept apart: {kept}")
    if wins:
        wv = pd.DataFrame(wins).pivot(index="name", columns="window", values="found")
        print("\nfound per window\n" + wv.round(3).to_string())
    if a.baseline:
        bfr, bun, brs, bgroup = load_carry(a.baseline, windows)
        print("\nbaseline units on the target tetrodes: best hybrid unit, agreement M / (n_a + n_b - M)")
        for g in sorted(out.target.unique()):
            ex_s, ex_e = hyb.excluded(hyb.TARGET, int(g), pulses=False)
            hu = sorted(u for u, gg in group.items() if gg == g)
            for u in sorted(v for v, gg in bgroup.items() if gg == g):
                m = (bun == u) & (brs == 0) & scored(bfr, n, ex_s, ex_e, windows)
                ta = np.sort(bfr[m])
                best = (0.0, None)
                for v in hu:
                    m2 = (un == v) & acc & scored(fr, n, ex_s, ex_e, windows)
                    tb = np.sort(fr[m2])
                    M = int(match(ta, tb)[1].sum())
                    ag = M / max(len(ta) + len(tb) - M, 1)
                    if ag > best[0]:
                        best = (ag, v)
                print(f"  tetrode {g} baseline unit {u}: {len(ta)} spikes -> hybrid unit {best[1]}, agreement {best[0]:.3f}")
    tag = "held" if a.held else "dev"
    out.to_csv(f"{a.run}/hybrid_score_{tag}.csv", index=False)


if __name__ == "__main__":
    main()
