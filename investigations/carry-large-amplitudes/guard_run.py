"""TTM-003-48H-2 sorted twice from the same seed bank, binary and re-seed sorts: without the guard (run
main) and with it (run amp_guard, 2026-11-07).

Units 0 to 39 come from the seed bank and keep their ids in both runs. The re-seeded units (id 2000 up)
that the two runs added on the same tetrode after the same window are paired in order of the
max-shift cosine of their templates in the first bank that holds them, down to PAIR_COS (the two runs
re-seed from the same sorts, so a cluster added by both has the same template). A unit left without a
partner gets, as nearest, the most similar template of its tetrode in the other run's bank.

Per window: fits, accepted fits, fits over 10 (a in main, a_matched in amp_guard) and how many of
those were accepted, units in the bank, and the log's match and total minutes. Per unit pair and
window: accepted fits, the template norm in the bank matched, the template change from that bank to
the next (norm of the difference over the norm before, as census.py), the difference between the two runs' templates over main's norm, and
where each run's accepted fits fall in the other run. An accepted fit counts as same_unit when the
other run has an accepted fit of the paired unit within TOL samples (0.3 ms); otherwise as other_unit
when it has an accepted fit of another unit of the tetrode within TOL (the nearest one is recorded),
as rejected when it has a fit there that is not accepted (the paired unit's if there is one, else the
nearest), and as no_fit when it has none.

From each run's exported sorting: per unit, the largest share of its spikes in one tenth of the
CYCLE-sample cycle counted from the first sample (docs/reports/2026-10-26_ttm003_bad_periods.md,
section 7; 0.1 for spikes spread evenly), and for the CCG_PAIRS, the cross-correlogram's mean count
per lag at lags up to 1 ms over its mean count per lag at 10 to 20 ms.

Arguments: output folder. Writes guard_run_windows.csv, guard_run_pairs.csv, guard_run_units.csv
(unit pair and window), guard_run_crosstab.csv (accepted fits of each unit by the other run's unit
and decision, over all windows), guard_run_tetrodes.csv (fits and accepted fits per tetrode, over
all windows), guard_run_clock.csv and guard_run_ccg.csv."""
import pathlib
import re
import sys

import numpy as np
import pandas as pd
import spikeinterface.full as si
from joblib import Parallel, delayed
from ttm.tracking import cosine_from_templates

B = "/nvme/neuropixels/tetrode_data/2026-11-03_09-01-38/sortings_carry"
RUNS = ("main", "amp_guard")
OUT = sys.argv[1]
NW = 96
BOUND = 10.0
PAIR_COS = 0.95
CYCLE = 300
CCG_PAIRS = [("amp_guard", 19, 2002), ("main", 19, 2010)]


def window(run, w):
    z = np.load(f"{B}/{run}/carry/spikes_w{w:02d}.npz")
    unit, reason = z["unit"], z["reason"]
    a = z["a_matched"] if "a_matched" in z.files else z["a"]
    acc = pd.Series(unit[reason == 0]).value_counts()
    return {"run": run, "w": w, "fits": unit.size, "accepted": int((reason == 0).sum()),
            "over_10": int((a > BOUND).sum()), "over_10_accepted": int(((a > BOUND) & (reason == 0)).sum()),
            "acc": acc}


def banks(run):
    out = []
    for w in range(NW):
        b = np.load(f"{B}/{run}/carry/bankin_w{w:02d}.npz")
        out.append((b["ids"], b["group"], b["T"].astype(np.float64)))
    return out


def log_minutes(run):
    pat = re.compile(r"w(\d+): .* match ([\d.]+) min, total ([\d.]+) min")
    rows = {}
    for line in pathlib.Path(f"{B}/{run}/ttm-sort.log").read_text().splitlines():
        m = pat.search(line)
        if m:
            rows[int(m[1])] = (float(m[2]), float(m[3]))
    return rows


res = Parallel(n_jobs=16)(delayed(window)(r, w) for r in RUNS for w in range(NW))
W = {(d["run"], d["w"]): d for d in res}
BK = {r: banks(r) for r in RUNS}
MIN = {r: log_minutes(r) for r in RUNS}

rows = []
for r in RUNS:
    for w in range(NW):
        d = W[r, w]
        rows.append({k: d[k] for k in ("run", "w", "fits", "accepted", "over_10", "over_10_accepted")}
                    | {"units": BK[r][w][0].size, "match_min": MIN[r][w][0], "total_min": MIN[r][w][1]})
pd.DataFrame(rows).to_csv(f"{OUT}/guard_run_windows.csv", index=False)


def first_window(run):
    first = {}
    for w in range(NW):
        for u in BK[run][w][0]:
            first.setdefault(int(u), w)
    return first


FIRST = {r: first_window(r) for r in RUNS}


def template(run, w, u):
    ids, grp, T = BK[run][w]
    k = int(np.flatnonzero(ids == u)[0])
    return int(grp[k]), T[k]


def cos(r, u, o, v, w):
    return cosine_from_templates(template(r, w, u)[1], template(o, w, v)[1], max_shift_samples=10)


pairs = [{"main": int(u), "amp_guard": int(u), "group": template("main", 0, u)[0], "first_w": 0, "cos_first": 1.0,
          "nearest": None} for u in BK["main"][0][0]]
added = {(r, w0, template(r, w0, u)[0], u) for r in RUNS for u, w0 in FIRST[r].items() if w0 > 0}
for w0, g in sorted({(w0, g) for _, w0, g, _ in added}):
    new = {r: [u for rr, ww, gg, u in added if (rr, ww, gg) == (r, w0, g)] for r in RUNS}
    c = sorted(((cos("main", u, "amp_guard", v, w0), u, v) for u in new["main"] for v in new["amp_guard"]),
               reverse=True)
    done = {r: set() for r in RUNS}
    for cv, u, v in c:
        if cv >= PAIR_COS and u not in done["main"] and v not in done["amp_guard"]:
            pairs.append({"main": u, "amp_guard": v, "group": g, "first_w": w0, "cos_first": round(cv, 4),
                          "nearest": None})
            done["main"].add(u)
            done["amp_guard"].add(v)
    for r, o in (("main", "amp_guard"), ("amp_guard", "main")):
        ids, grp, _ = BK[o][w0]
        for u in new[r]:
            if u in done[r]:
                continue
            cv, v = max((cos(r, u, o, int(v), w0), int(v)) for v in ids[grp == g])
            pairs.append({r: u, o: None, "group": g, "first_w": w0, "cos_first": round(cv, 4), "nearest": v})
P = pd.DataFrame(pairs, columns=["main", "amp_guard", "group", "first_w", "cos_first", "nearest"])
P[["main", "amp_guard", "nearest"]] = P[["main", "amp_guard", "nearest"]].astype("Int64")
P.assign(tetrode=P.group + 1).drop(columns="group").to_csv(f"{OUT}/guard_run_pairs.csv", index=False)

urows = []
for p in pairs:
    for w in range(min(FIRST["main"].get(p["main"], NW) if p["main"] is not None else NW,
                       FIRST["amp_guard"].get(p["amp_guard"], NW) if p["amp_guard"] is not None else NW), NW):
        row = {"w": w, "unit_main": p["main"], "unit_amp_guard": p["amp_guard"], "tetrode": p["group"] + 1}
        for r in RUNS:
            u = p[r]
            if u is None or u not in BK[r][w][0]:
                continue
            _, t = template(r, w, u)
            row[f"accepted_{r}"] = int(W[r, w]["acc"].get(u, 0))
            row[f"norm_{r}"] = float(np.sqrt((t ** 2).sum()))
            if w + 1 < NW:
                _, t1 = template(r, w + 1, u)
                row[f"change_{r}"] = float(np.sqrt(((t1 - t) ** 2).sum()) / np.sqrt((t ** 2).sum()))
        if p["main"] is not None and p["amp_guard"] is not None and \
                p["main"] in BK["main"][w][0] and p["amp_guard"] in BK["amp_guard"][w][0]:
            _, ta = template("main", w, p["main"])
            _, tb = template("amp_guard", w, p["amp_guard"])
            row["between_runs"] = float(np.sqrt(((tb - ta) ** 2).sum()) / np.sqrt((ta ** 2).sum()))
        urows.append(row)
U = pd.DataFrame(urows)
U[["unit_main", "unit_amp_guard"]] = U[["unit_main", "unit_amp_guard"]].astype("Int64")


def fits(run, w):
    z = np.load(f"{B}/{run}/carry/spikes_w{w:02d}.npz")
    ids, grp, _ = BK[run][w]
    g = pd.Series(grp, index=ids).loc[z["unit"]].to_numpy()
    return z["frame"].astype(np.int64), z["unit"].astype(np.int64), z["reason"], g


def agreement(w):
    """For each accepted fit of one run, the other run's fit on the same tetrode within TOL samples,
    preferring in order the paired unit's accepted fit, the nearest accepted fit, the paired unit's
    fit and the nearest fit: its unit (-1 for none) and whether it was accepted."""
    f = {r: fits(r, w) for r in RUNS}
    out = []
    for r, o in (("main", "amp_guard"), ("amp_guard", "main")):
        fr, un, rs, g = f[r]
        ofr, oun, ors, og = f[o]
        acc = rs == 0
        fr, un, g = fr[acc], un[acc], g[acc].astype(np.int64)
        paired = np.array([pair_of[r].get(int(u), NONE) for u in un], dtype=np.int64)
        oacc = ors == 0
        # in order of preference: the paired unit accepted, any unit accepted, the paired unit, any fit
        tiers = [(oun[oacc], ofr[oacc], oun[oacc], paired), (og[oacc], ofr[oacc], oun[oacc], g),
                 (oun, ofr, oun, paired), (og, ofr, oun, g)]
        unit_to = np.full(fr.size, -1, dtype=np.int64)
        acc_to = np.zeros(fr.size, bool)
        left = np.ones(fr.size, bool)
        for t, (okey, oframe, ounit, qkey) in enumerate(tiers):
            hit, k = nearest(okey.astype(np.int64) * 10**12 + oframe, qkey[left] * 10**12 + fr[left])
            idx = np.flatnonzero(left)[hit]
            unit_to[idx] = ounit[k[hit]]
            acc_to[idx] = t < 2
            left[idx] = False
        d = pd.DataFrame({"run_from": r, "w": w, "unit_from": un, "unit_to": unit_to, "accepted_to": acc_to})
        out.append(d.value_counts().rename("n").reset_index())
    return pd.concat(out)


def nearest(key, q):
    """For each query key, whether a key lies within TOL, and the index of the nearest such key."""
    if key.size == 0:
        return np.zeros(q.size, bool), np.zeros(q.size, np.int64)
    order = np.argsort(key, kind="stable")
    ks = key[order]
    i = np.searchsorted(ks, q)
    lo, hi = np.clip(i - 1, 0, ks.size - 1), np.clip(i, 0, ks.size - 1)
    d_lo, d_hi = np.abs(ks[lo] - q), np.abs(ks[hi] - q)
    j = np.where(d_hi < d_lo, hi, lo)
    return np.minimum(d_lo, d_hi) <= TOL, order[j]


TOL = 9
NONE = -10**6
pair_of = {r: {p[r]: p[o] for p in pairs if p[r] is not None and p[o] is not None}
           for r, o in (("main", "amp_guard"), ("amp_guard", "main"))}
A = pd.concat(Parallel(n_jobs=16)(delayed(agreement)(w) for w in range(NW)))
A["paired"] = [pair_of[r].get(u) == t for r, u, t in zip(A.run_from, A.unit_from, A.unit_to)]
A["kind"] = np.select([A.paired & A.accepted_to, A.accepted_to, A.unit_to >= 0],
                      ["same_unit", "other_unit", "rejected"], "no_fit")
K = A.pivot_table(index=["run_from", "w", "unit_from"], columns="kind", values="n", aggfunc="sum",
                  fill_value=0).reset_index()
for r in RUNS:
    k = K[K.run_from == r].drop(columns="run_from").rename(
        columns={c: f"{c}_{r}_in_other" for c in ("same_unit", "other_unit", "rejected", "no_fit")})
    k["unit_from"] = k["unit_from"].astype("Int64")
    U = U.merge(k.rename(columns={"unit_from": f"unit_{r}"}), on=["w", f"unit_{r}"], how="left")
counts = [c for c in U.columns if c.startswith(("accepted_", "same_unit_", "other_unit_", "rejected_", "no_fit_"))]
U[counts] = U[counts].astype("Int64")
U.to_csv(f"{OUT}/guard_run_units.csv", index=False, float_format="%.4g")
(A.groupby(["run_from", "unit_from", "unit_to", "accepted_to"]).n.sum().reset_index()
 .to_csv(f"{OUT}/guard_run_crosstab.csv", index=False))


def tetrode_counts(run, w):
    _, _, rs, g = fits(run, w)
    return pd.DataFrame({"run": run, "tetrode": g + 1, "fits": 1, "accepted": rs == 0}).groupby(
        ["run", "tetrode"]).sum()


(pd.concat(Parallel(n_jobs=16)(delayed(tetrode_counts)(r, w) for r in RUNS for w in range(NW)))
 .groupby(["run", "tetrode"]).sum().reset_index().to_csv(f"{OUT}/guard_run_tetrodes.csv", index=False))


def ccg_ratio(a, b, fs):
    """Cross-correlogram of a (every k-th spike, leaving 300,000 to 600,000) against b: its mean count
    per lag at lags up to 1 ms, over its mean count per lag at 10 to 20 ms."""
    a = a[::max(1, a.size // 300000)]
    n1, n10, n20 = round(0.001 * fs), round(0.01 * fs), round(0.02 * fs)
    d = np.concatenate([b[lo:hi] - x for x, lo, hi in zip(a, np.searchsorted(b, a - n20), np.searchsorted(b, a + n20))])
    d = np.abs(d)
    near = (d <= n1).sum() / (2 * n1 + 1)
    flank = ((d >= n10) & (d < n20)).sum() / (2 * (n20 - n10))
    return near / flank


crows = []
SORT = {}
for r in RUNS:
    s = si.load(f"{B}/{r}/sorting")
    SORT[r] = s
    for u, g in zip(s.unit_ids, s.get_property("group")):
        tr = s.get_unit_spike_train(u)
        crows.append({"run": r, "unit": int(u), "tetrode": int(g) + 1, "spikes": tr.size,
                      "top_tenth": np.bincount((tr % CYCLE) * 10 // CYCLE, minlength=10).max() / max(tr.size, 1)})
pd.DataFrame(crows).to_csv(f"{OUT}/guard_run_clock.csv", index=False, float_format="%.4g")
ccg = [{"run": r, "unit_a": u, "unit_b": v,
        "ccg_within_1ms_over_10_20ms": ccg_ratio(SORT[r].get_unit_spike_train(u).astype(np.int64),
                                                 SORT[r].get_unit_spike_train(v).astype(np.int64),
                                                 SORT[r].get_sampling_frequency())}
       for r, u, v in CCG_PAIRS]
pd.DataFrame(ccg).to_csv(f"{OUT}/guard_run_ccg.csv", index=False, float_format="%.4g")
print(P.to_string())
