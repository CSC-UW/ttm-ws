"""What two matcher arms admit, head to head, over the windows both carried.

Ground truth: recall of the injected spikes pooled over units and windows, by
the spike's size relative to its unit's size in that window (bins of the size
factor) and by class (isolated, burst lead, burst tail, first in-pulse spike,
half-size in-pulse train).

Real units (ids under 1000): per arm, accepted spikes that the other arm also
accepted on the same unit (within 10 samples), accepted on another unit of the
tetrode, or did not accept at all; for each group, the mean over units and
windows (weighted by spikes) of the unit's median snr, peeled cosine and fit
amplitude over the unit's median fit.

Writes ``results/admitted_<A>_vs_<B>[_<reference>]_{size,class,real}.csv``,
with ``_aligned_seed`` under ``BAKE_REFERENCE=aligned_seed``.

Run: [BAKE_REFERENCE=aligned_seed] .venv/bin/python investigations/carry-matchers/compare_admitted.py A B
"""

from __future__ import annotations

import argparse
import pathlib
import sys

import numpy as np
import pandas as pd

HERE = pathlib.Path(__file__).parent
sys.path.insert(0, str(HERE.parent / "carry-bakeoff"))
import _bake as bk  # noqa: E402
import score as sc  # noqa: E402

ROOT = bk.BAKE / "matchers"
BINS = [0.0, 0.4, 0.5, 0.55, 0.6, 0.7, 0.8, 0.9, 1.1, np.inf]


def windows(d: pathlib.Path) -> list[int]:
    return sorted(int(p.stem[-2:]) for p in d.glob("spikes_w*.npz"))


def accepted(d: pathlib.Path, w: int) -> dict:
    sp = np.load(d / f"spikes_w{w:02d}.npz")
    acc = sp["reason"] == 0
    out = {k: sp[k][acc] for k in ("frame", "unit", "a", "snr", "cos_pl")}
    o = np.argsort(out["frame"], kind="stable")
    return {k: v[o] for k, v in out.items()}


def gt_found(sp: dict, gt, mw) -> np.ndarray:
    found = np.zeros(mw.sum(), bool)
    gfr, gun = gt["frame"][mw], gt["unit"][mw]
    for i in np.unique(gun):
        m = gun == i
        found[m] = sc.near(gfr[m], sp["frame"][sp["unit"] == 1000 + i])
    return found


def real_groups(me: dict, them: dict, grp: dict) -> pd.DataFrame:
    rows = []
    tet_of = np.vectorize(grp.get)
    them_tet = tet_of(them["unit"]) if them["unit"].size else np.zeros(0, int)
    med = {u: np.median(me["a"][me["unit"] == u]) for u in np.unique(me["unit"])}
    for u in np.unique(me["unit"]):
        if u >= 1000:
            continue
        m = me["unit"] == u
        fr = me["frame"][m]
        same = sc.near(fr, them["frame"][them["unit"] == u])
        o = (them_tet == grp[u]) & (them["unit"] != u)
        other = ~same & sc.near(fr, them["frame"][o])
        for name, k in (("both", same), ("other_unit", other), ("only", ~same & ~other)):
            rows.append({"unit": int(u), "group": name, "n": int(k.sum()), "n_unit": int(m.sum()),
                         "snr": np.median(me["snr"][m][k]) if k.any() else np.nan,
                         "cos_pl": np.median(me["cos_pl"][m][k]) if k.any() else np.nan,
                         "a_rel": np.median(me["a"][m][k]) / med[u] if k.any() else np.nan})
    return pd.DataFrame(rows)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("a")
    ap.add_argument("b")
    args = ap.parse_args()
    da, db = ROOT / args.a, ROOT / args.b
    ws = sorted(set(windows(da)) & set(windows(db)))
    gt = np.load(bk.BAKE / "gt.npz")
    b0 = bk.Bank.load(bk.BAKE / "bank_start.npz")
    grp = dict(zip(b0.ids.tolist(), b0.group.tolist()))
    g_rows, r_rows = [], []
    for w in ws:
        sa, sb = accepted(da, w), accepted(db, w)
        mw = (gt["frame"] >= w * bk.WIN) & (gt["frame"] < (w + 1) * bk.WIN)
        rel = gt["size"][mw] / gt["size_win"][gt["unit"][mw], w]
        g_rows.append(pd.DataFrame({"window": w, "gt": gt["unit"][mw], "cls": gt["cls"][mw], "rel": rel,
                                    "found_a": gt_found(sa, gt, mw), "found_b": gt_found(sb, gt, mw)}))
        for arm, me, them in ((args.a, sa, sb), (args.b, sb, sa)):
            r = real_groups(me, them, grp)
            r.insert(0, "arm", arm)
            r.insert(1, "window", w)
            r_rows.append(r)
    g = pd.concat(g_rows, ignore_index=True)
    g["size_bin"] = pd.cut(g["rel"], BINS, right=False)
    agg = {"n": ("found_a", "size"), f"recall_{args.a}": ("found_a", "mean"), f"recall_{args.b}": ("found_b", "mean"),
           "only_a": ("only_a", "mean"), "only_b": ("only_b", "mean")}
    g["only_a"] = g.found_a & ~g.found_b
    g["only_b"] = g.found_b & ~g.found_a
    by_size = g.groupby("size_bin", observed=True).agg(**agg)
    g["class"] = np.array(sc.CLASSES)[g["cls"]]
    by_class = g.groupby("class", sort=False).agg(**agg)
    r = pd.concat(r_rows, ignore_index=True)
    real = (r.groupby(["arm", "group"], sort=False)
            .apply(lambda x: pd.Series({"n": x.n.sum(), "share": x.n.sum() / x.n_unit.sum(),
                                        "snr": np.average(x.snr.fillna(0), weights=x.n) if x.n.sum() else np.nan,
                                        "cos_pl": np.average(x.cos_pl.fillna(0), weights=x.n) if x.n.sum() else np.nan,
                                        "a_rel": np.average(x.a_rel.fillna(0), weights=x.n) if x.n.sum() else np.nan}),
                   include_groups=False))
    out = HERE / "results"
    out.mkdir(exist_ok=True)
    tag = f"admitted_{args.a}_vs_{args.b}" + ("" if bk.REFERENCE == "global" else f"_{bk.REFERENCE}")
    by_size.to_csv(out / f"{tag}_size.csv")
    by_class.to_csv(out / f"{tag}_class.csv")
    real.to_csv(out / f"{tag}_real.csv")
    pd.set_option("display.width", 200)
    print(f"windows {ws[0]}-{ws[-1]}")
    for t in (by_size, by_class, real):
        print(t.to_string(float_format=lambda v: f"{v:.3f}"), "\n")


if __name__ == "__main__":
    main()
