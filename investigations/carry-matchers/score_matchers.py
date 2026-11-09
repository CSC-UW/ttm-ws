"""Score matcher arms on the hybrid ground truth and summarize them side by side.

Per arm, ``investigations/carry-bakeoff/score.py``'s ``score_arm`` (recall,
precision, recall by spike class, template tracking; real-unit measures),
written to ``<arm>/score_gt.csv`` and ``<arm>/score_real.csv`` (not for the
carry bake-off's own arms, whose files stay as they are), then per
window, pooled over ground-truth units of 6 MAD or less (small) and more
(large) as in ``compare_carries.py``. Added here:

- ``other_near_gt``: the share of found ground-truth spikes with an accepted
  spike of another unit of the tetrode within 7 samples, less the same share
  3 ms later (chance). A remainder of a spike re-detected as another unit's
  spike raises it.
- ``chunk_tail``: accepted fits in the last tenth of each 1 s matching chunk
  over those in the first tenth, all units. A matcher that stops a chunk early
  loses fits toward its end.
- ``refr_ratio``: per real unit and window (200 accepted or more), fits the
  refractory rule removed over accepted fits; median and 90th percentile.
- ``match_min``: matching minutes per window from the arm's log (the server
  was shared, so these are not benchmarks).

An arm is a directory under ``<bake>/matchers/`` (``<bake>`` as in
``run_matchers.py``) or, given as ``arms/NAME``, one of the carry bake-off's
own arms.

Writes ``results/<out>_windows.csv`` and ``results/<out>_summary.csv`` (means
over windows) for the arms given; ``--out`` is ``matchers`` by default.

``--reuse`` reads an arm's ``score_gt.csv`` and ``score_real.csv`` instead of
scoring it again when both are newer than its last ``spikes_w*.npz`` (arms
under ``<bake>/matchers/`` only).

Run: [BAKE_REFERENCE=aligned_seed] .venv/bin/python investigations/carry-matchers/score_matchers.py ARM [ARM ...]
     [--out NAME] [--reuse]
"""

from __future__ import annotations

import argparse
import json
import pathlib
import re
import sys

import numpy as np
import pandas as pd

HERE = pathlib.Path(__file__).parent
sys.path.insert(0, str(HERE.parent / "carry-bakeoff"))
import _bake as bk  # noqa: E402
import score as sc  # noqa: E402
from compare_carries import pooled  # noqa: E402

ROOT = bk.BAKE / "matchers"
NEAR = 7
LAG = int(0.003 * bk.FS)
CHUNK = int(bk.FS)


def arm_dir(name: str) -> pathlib.Path:
    return bk.BAKE / name if name.startswith("arms/") else ROOT / name


def other_near(gt_frames: np.ndarray, other: np.ndarray) -> float:
    if gt_frames.size == 0:
        return np.nan
    hit = sc.near(gt_frames, other, NEAR).mean()
    chance = sc.near(gt_frames + LAG, other, NEAR).mean()
    return float(hit - chance)


def extra_measures(d: pathlib.Path, w: int, gt, b0: bk.Bank, small, large) -> dict:
    sp = np.load(d / f"spikes_w{w:02d}.npz")
    acc = sp["reason"] == 0
    fr, un = sp["frame"][acc], sp["unit"][acc]
    a, b = w * bk.WIN, (w + 1) * bk.WIN
    pos = (fr - a) % CHUNK
    out = {"chunk_tail": float((pos >= 0.9 * CHUNK).sum() / max((pos < 0.1 * CHUNK).sum(), 1))}
    mw = (gt["frame"] >= a) & (gt["frame"] < b)
    grp = dict(zip(b0.ids.tolist(), b0.group.tolist()))
    vals = {"small": [], "large": []}
    for i in range(len(gt["group"])):
        u, g = 1000 + i, int(gt["group"][i])
        gi = np.sort(gt["frame"][mw & (gt["unit"] == i)])
        mine = np.sort(fr[un == u])
        found = gi[sc.near(gi, mine)]
        tet = np.isin(un, b0.ids[b0.group == g]) & (un != u)
        val = other_near(found, np.sort(fr[tet]))
        vals["small" if i in small else "large"].append((val, found.size))
    for k, v in vals.items():
        v = [(x, n) for x, n in v if np.isfinite(x) and n > 0]
        out[f"other_near_gt_{k}"] = float(np.average([x for x, _ in v], weights=[n for _, n in v])) if v else np.nan
    ratios = []
    for u in b0.ids[b0.ids < 1000]:
        m = sp["unit"] == u
        n_acc = int((m & acc).sum())
        if n_acc >= 200:
            ratios.append(int((m & (sp["reason"] == 3)).sum()) / n_acc)
    out["refr_ratio_median"] = float(np.median(ratios)) if ratios else np.nan
    out["refr_ratio_p90"] = float(np.quantile(ratios, 0.9)) if ratios else np.nan
    out["fits"] = int(acc.size)
    out["accepted"] = int(acc.sum())
    return out


def match_minutes(d: pathlib.Path) -> dict:
    log = ROOT / "logs" / f"{d.name}.log"
    if not log.exists():
        return {}
    pat = re.compile(rf"{re.escape(d.name)} w(\d+): .*match ([\d.]+) min")
    return {int(m.group(1)): float(m.group(2)) for m in map(pat.search, log.read_text().splitlines()) if m}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("arms", nargs="+")
    ap.add_argument("--out", default="matchers")
    ap.add_argument("--reuse", action="store_true")
    a = ap.parse_args()
    plan = json.loads((bk.BAKE / "gt_plan.json").read_text())
    small = [p["gt"] for p in plan if p["trough_mad"] <= 6]
    large = [p["gt"] for p in plan if p["trough_mad"] > 6]
    leaves = [p["gt"] for p in plan if p["kind"] == "leaves"]
    gt = np.load(bk.BAKE / "gt.npz")
    b0 = bk.Bank.load(bk.BAKE / "bank_start.npz")
    rows = []
    for name in a.arms:
        d = arm_dir(name)
        fg, fr = d / "score_gt.csv", d / "score_real.csv"
        last = max(p.stat().st_mtime for p in d.glob("spikes_w*.npz"))
        if (a.reuse and d.parent == ROOT and fg.exists() and fr.exists()
                and min(fg.stat().st_mtime, fr.stat().st_mtime) > last):
            g, r = pd.read_csv(fg), pd.read_csv(fr)
        else:
            g, r = sc.score_arm(d)
        if d.parent == ROOT:
            g.to_csv(d / "score_gt.csv", index=False)
            r.to_csv(d / "score_real.csv", index=False)
        mins = match_minutes(d)
        for w, gw in g.groupby("window"):
            row = {"arm": name, "window": w}
            keep = gw[~gw["gt"].isin(leaves) | (w < 6)]
            for cname, mem in (("small", small), ("large", large)):
                p = pooled(keep, mem)
                f1 = 2 * p.recall * p.precision / max(p.recall + p.precision, 1e-12)
                row.update({f"{k}_{cname}": v for k, v in p.items()})
                row[f"f1_{cname}"] = f1
            rw = r[r.window == w]
            row.update({"real_n": int(rw.n.sum()), "real_took_gt": int(rw.took_gt.sum()),
                        "real_energy_min": rw.energy_rel.min()})
            row.update(extra_measures(d, int(w), gt, b0, small, large))
            row["match_min"] = mins.get(int(w), np.nan)
            rows.append(row)
    df = pd.DataFrame(rows)
    (HERE / "results").mkdir(exist_ok=True)
    df.to_csv(HERE / "results" / f"{a.out}_windows.csv", index=False)
    cols = ["recall_small", "precision_small", "f1_small", "recall_large", "precision_large", "f1_large",
            "laser_half_large", "tail_large", "event_large", "taken_small", "taken_large", "scale_min_small",
            "other_near_gt_small", "other_near_gt_large", "chunk_tail", "refr_ratio_median", "refr_ratio_p90",
            "real_n", "real_took_gt", "fits", "accepted", "match_min"]
    summ = df.groupby("arm", sort=False)[cols].mean()
    summ.insert(0, "windows", df.groupby("arm", sort=False).window.count())
    summ.to_csv(HERE / "results" / f"{a.out}_summary.csv")
    pd.set_option("display.width", 250)
    print(summ.T.to_string(float_format=lambda v: f"{v:.3f}"))


if __name__ == "__main__":
    main()
