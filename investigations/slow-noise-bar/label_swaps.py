"""Units of two runs of one recording whose best match changes along the recording.

Usage: ~/projects/ttm-ws/.venv/bin/python label_swaps.py MAIN_RUN RUN OUT_CSV

For each tetrode TT4 to TT12, each 6 h block and each unit of either run with 1,000 spikes or more in the
block, the unit of the other run with the largest agreement: spikes within 5 samples of each other over the
spikes of both, 2 n / (n_a + n_b) with n the mean of the two one-sided counts. A unit changes its match when
its best unit is not the same in every block in which the best agreement is 0.3 or more. The lag between the
runs is 0: they share a binary and, for the units of the seed bank, their first templates.
Writes one row per run, unit and block, and prints the units that change. For a tetrode with such units it
also writes, to OUT_CSV's name with _templates added, their templates' cosines in each window (the largest
over shifts of up to 8 samples, of the templates carried into the window): each unit to itself a window
before, the units of one run to each other, and the units of the two runs to each other.
"""
import itertools
import pathlib
import sys

import numpy as np
import pandas as pd
import spikeinterface as si

BLOCK_H, MIN_SPIKES, NEAR, MIN_AGREE = 6, 1000, 5, 0.3


def load(run):
    s = si.load(f"{run}/sorting")
    group = dict(zip(s.unit_ids.tolist(), np.asarray(s.get_property("group")).astype(int)))
    trains = {u: np.sort(s.get_unit_spike_train(u)) for u, g in group.items() if 3 <= g <= 11}
    return s.get_sampling_frequency(), trains, group


def near(x, y):
    i = np.searchsorted(y, x)
    d = np.minimum(np.abs(x - y[np.clip(i - 1, 0, y.size - 1)]), np.abs(x - y[np.clip(i, 0, y.size - 1)]))
    return int((d <= NEAR).sum())


def window_templates(run, units):
    out = {}
    for f in sorted(pathlib.Path(run).glob("carry/bankin_w*.npz")):
        z = np.load(f)
        ids = z["ids"].tolist()
        out[int(f.stem[8:])] = {u: z["T"][ids.index(u)].astype(np.float64) for u in units if u in ids}
    return out


def cosine(x, y):
    return max(float((np.roll(x, k, axis=0) * y).sum()) for k in range(-8, 9)) / (np.linalg.norm(x) * np.linalg.norm(y))


def template_rows(runs, changed):
    """``runs`` is {name: directory} and ``changed`` {tetrode: {name: units}}."""
    rows = []
    for tet, by_run in changed.items():
        T = {name: window_templates(d, by_run.get(name, [])) for name, d in runs.items()}
        for w in sorted(T["main"]):
            now = [((name, u), t) for name in runs for u, t in T[name][w].items()]
            rows += [(tet, w, f"{name} {u}", f"{name} {u}, window before", cosine(t, T[name][w - 1][u]))
                     for (name, u), t in now if u in T[name].get(w - 1, {})]
            rows += [(tet, w, f"{a[0]} {a[1]}", f"{b[0]} {b[1]}", cosine(x, y))
                     for (a, x), (b, y) in itertools.combinations(now, 2)]
    return pd.DataFrame(rows, columns=["tetrode", "window", "unit", "other", "cosine"]).round(4)


def main():
    main_dir, run_dir, out = sys.argv[1:4]
    fs, A, ga = load(main_dir)
    _, B, gb = load(run_dir)
    end = max(t[-1] for t in A.values() if t.size)
    edges = np.arange(0, end + 1 + int(BLOCK_H * 3600 * fs), int(BLOCK_H * 3600 * fs))
    rows = []
    for g in range(3, 12):
        ua, ub = [u for u in A if ga[u] == g], [u for u in B if gb[u] == g]
        for h, (a, b) in enumerate(itertools.pairwise(edges)):
            ta = {u: A[u][(A[u] >= a) & (A[u] < b)] for u in ua}
            tb = {u: B[u][(B[u] >= a) & (B[u] < b)] for u in ub}
            agree = pd.DataFrame(0.0, index=ua, columns=ub)
            for u in ua:
                for v in ub:
                    if ta[u].size and tb[v].size:
                        n = 0.5 * (near(ta[u], tb[v]) + near(tb[v], ta[u]))
                        agree.loc[u, v] = 2 * n / (ta[u].size + tb[v].size)
            for name, trains, table in (("main", ta, agree), ("run", tb, agree.T)):
                for u, t in trains.items():
                    if t.size >= MIN_SPIKES:
                        rows.append(dict(run=name, tetrode=f"TT{g + 1}", unit=u, start_h=h * BLOCK_H, spikes=t.size,
                                         best_unit=table.loc[u].idxmax(), agreement=round(table.loc[u].max(), 3)))
    d = pd.DataFrame(rows).sort_values(["run", "unit", "start_h"])
    d.to_csv(out, index=False)
    ok = d[d.agreement >= MIN_AGREE]
    changed = ok.groupby(["run", "unit"]).best_unit.nunique()
    print(d.groupby("run").unit.nunique().to_dict(), "units; matched in some block", ok.groupby("run").unit.nunique().to_dict())
    found = {}
    for r, u in changed[changed > 1].index:
        x = d[(d.run == r) & (d.unit == u)]
        found.setdefault(x.tetrode.iloc[0], {}).setdefault(r, []).append(u)
        print(r, x.tetrode.iloc[0], u, [(int(h), int(v), float(k)) for h, v, k in zip(x.start_h, x.best_unit, x.agreement)])
    if found:
        path = pathlib.Path(out)
        template_rows({"main": main_dir, "run": run_dir}, found).to_csv(path.with_name(f"{path.stem}_templates.csv"), index=False)


if __name__ == "__main__":
    main()
