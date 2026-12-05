"""What one carry accepts that another of the same session does not, on the windows with laser pulses.

For runs A and B of one session on the same binary and the units table native_48h.py wrote for them, each
spike a run accepted (reason 0 in carry/spikes_wNN.npz) in a window with pulses is put in the first class
that holds for it in the other run, within TOL samples of its frame plus the units table's lag:
- "same": the other run accepted a spike of the unit that holds most of this unit's spikes (if it holds 0.3
  or more of them);
- "other": the other run accepted a spike of another unit on the tetrode;
- "multi_unit": the other run rejected a fit there as refractory (its multi-unit unit);
- "floor", "shape", "bad_period": the other run rejected a fit there for that reason;
- "none": the other run returned no fit on the tetrode there.
Per run, unit and class: spikes; median snr, matched amplitude and cos_pl of the run's own fits; and the
rates from onset to 10 ms after it ("onset") and from 10 ms after onset to offset ("in_pulse") over the rate
outside onset to offset plus 100 ms, as in native_48h.py, all over the pulsed windows only and outside the
tetrode's bad periods.
~/projects/ttm-ws/.venv/bin/python native_48h_dropped.py RUN_A RUN_B UNITS_CSV OUT_CSV"""
import json
import pathlib
import sys

import numpy as np
import pandas as pd
import spikeinterface as si
from ttm import carry as cr

from native_48h import ONSET_MS, POST_MS, ROOT, inside, merge, near

TOL = 5
CLASSES = ["same", "other", "multi_unit", "floor", "shape", "bad_period", "none"]
REASON_CLASS = {1: "floor", 2: "shape", 3: "multi_unit", 5: "bad_period"}
COLS = ["frame", "unit", "a_matched", "snr", "cos_pl", "reason"]


def window(run, w):
    z = np.load(pathlib.Path(run) / "carry" / f"spikes_w{w:02d}.npz")
    b = np.load(pathlib.Path(run) / "carry" / f"bankin_w{w:02d}.npz")
    d = {c: z[c] for c in COLS}
    lut = np.full(int(b["ids"].max()) + 1, -1)
    lut[b["ids"].astype(int)] = b["group"].astype(int)
    d["group"] = lut[d["unit"]]
    return d


def classify(X, Y, g, mapping):
    """Class index per accepted fit of X on tetrode g, against Y's fits there."""
    mx = (X["group"] == g) & (X["reason"] == 0)
    fx, ux = X["frame"][mx], X["unit"][mx]
    my = Y["group"] == g
    fy, uy, ry = Y["frame"][my], Y["unit"][my], Y["reason"][my]
    cls = np.full(fx.size, CLASSES.index("none"))
    if fy.size < 2 or fx.size == 0:
        return mx, cls
    lag = np.array([mapping.get(int(u), (None, 0))[1] for u in ux])
    t = fx + lag
    for r in (5, 2, 1, 3):
        s = np.sort(fy[ry == r])
        if s.size > 1:
            cls[near(s, t) <= TOL] = CLASSES.index(REASON_CLASS[r])
    acc = ry == 0
    s = np.sort(fy[acc])
    if s.size > 1:
        cls[near(s, t) <= TOL] = CLASSES.index("other")
    for u in np.unique(ux):
        v = mapping.get(int(u), (None, 0))[0]
        if v is None:
            continue
        s = np.sort(fy[acc & (uy == v)])
        k = ux == u
        if s.size > 1:
            hit = near(s, t[k]) <= TOL
            idx = np.flatnonzero(k)[hit]
            cls[idx] = CLASSES.index("same")
    return mx, cls


def main():
    a_dir, b_dir, units_csv, out = sys.argv[1:5]
    names = (pathlib.Path(a_dir).name, pathlib.Path(b_dir).name)
    U = pd.read_csv(units_csv)
    maps = {}
    for name in names:
        r = U[U.run == name]
        maps[name] = {int(u): ((int(v) if h >= 0.3 else None), int(L))
                      for u, v, h, L in zip(r.unit, r.best_unit.fillna(-1), r.held.fillna(0), r.best_lag.fillna(0))}
    inp = json.load(open(pathlib.Path(a_dir) / "carry_params.json"))["inputs"]
    rec = si.load(inp["binary"])
    fs, n = rec.get_sampling_frequency(), rec.get_num_frames()
    wf = int(1800.0 * fs)
    pp = pathlib.Path(inp["pulses"])
    on, off = cr.read_pulses(pp if pp.is_absolute() else ROOT / pp, fs)
    bad = cr.read_bad_periods(inp["bad_periods"], fs) if inp["bad_periods"] != "None" else {}
    o10, p100 = int(ONSET_MS * 1e-3 * fs), int(POST_MS * 1e-3 * fs)
    wins = sorted(set((on // wf).astype(int)))
    span = merge([(w * wf, min((w + 1) * wf, n)) for w in wins])

    acc = {}
    for w in wins:
        A, B = window(a_dir, w), window(b_dir, w)
        for g in sorted(set(A["group"]) | set(B["group"])):
            for name, X, Y, mp in ((names[0], A, B, maps[names[0]]), (names[1], B, A, maps[names[1]])):
                mx, cls = classify(X, Y, g, mp)
                if cls.size == 0:
                    continue
                d = pd.DataFrame({"frame": X["frame"][mx], "unit": X["unit"][mx], "cls": cls,
                                  "a": X["a_matched"][mx], "snr": X["snr"][mx], "cos_pl": X["cos_pl"][mx]})
                acc.setdefault((name, int(g)), []).append(d)
        print(f"w{w:02d}", flush=True)

    rows = []
    for (name, g), parts in sorted(acc.items()):
        d = pd.concat(parts, ignore_index=True)
        bg = merge(bad.get(g, []))
        ok = ~(inside(on, bg) | (np.searchsorted(bg[:, 0], on) != np.searchsorted(bg[:, 0], off + p100)))
        ivs = dict(in_pulse=merge(zip(on[ok] + o10, off[ok])), onset=merge(zip(on[ok], on[ok] + o10)))
        excl = merge(list(zip(on, off + p100)) + [tuple(x) for x in bg])
        t_span = int(np.sum(span[:, 1] - span[:, 0]))
        lo = np.maximum(excl[:, 0][:, None], span[:, 0][None, :])
        hi = np.minimum(excl[:, 1][:, None], span[:, 1][None, :])
        t_out = (t_span - int(np.sum(np.clip(hi - lo, 0, None)))) / fs
        f = d.frame.to_numpy()
        d["out"] = ~inside(f, excl)
        for k, iv in ivs.items():
            d[k] = inside(f, iv)
        dur = {k: np.sum(iv[:, 1] - iv[:, 0]) / fs for k, iv in ivs.items()}
        for (u, c), e in d.groupby(["unit", "cls"]):
            rate_out = e.out.sum() / t_out
            row = dict(run=name, tetrode=f"TT{g + 1}", unit=int(u), cls=CLASSES[c], spikes=len(e),
                       snr=e.snr.median(), a=e.a.median(), cos_pl=e.cos_pl.median(), n_out=int(e.out.sum()),
                       rate_out_hz=rate_out)
            for k in ivs:
                row[f"n_{k}"] = int(e[k].sum())
                row[k] = (e[k].sum() / dur[k]) / rate_out if rate_out > 0 else np.nan
            rows.append(row)
    pd.DataFrame(rows).round(5).to_csv(out, index=False)


if __name__ == "__main__":
    main()
