"""Side by side: score.py's results for several runs of the template hybrid (template_score.csv and
template_score_windows.csv in each run directory). Per planted unit found/false and burst-tail found; medians
over the plain units and over all but the "similar" ones; and, per run, how much found moves between windows:
the median over the units of constant size (course "flat") of (largest - smallest) window found, and of the mean
absolute window-to-window change.
With --csv PATH, also writes every run's per-unit rows and per-window found to PATH and PATH's _windows twin.
~/projects/ttm-ws/.venv/bin/python compare.py [--csv PATH] NAME=RUN_DIR [NAME=RUN_DIR ...]"""
import sys

import numpy as np
import pandas as pd

args = sys.argv[1:]
csv = None
if "--csv" in args:
    i = args.index("--csv")
    csv = args[i + 1]
    del args[i:i + 2]
runs = dict(a.split("=", 1) for a in args)
tabs = {k: pd.read_csv(f"{v}/template_score.csv").set_index("gt") for k, v in runs.items()}
wins = {k: pd.read_csv(f"{v}/template_score_windows.csv") for k, v in runs.items()}
first = next(iter(tabs.values()))
cols = {k: t.found.map("{:.2f}".format) + "/" + t.false.map("{:.2f}".format) for k, t in tabs.items()}
out = pd.concat([first[["tetrode", "mad", "kind", "course"]], pd.DataFrame(cols)], axis=1)
order = [f"GT{i}" for i in range(len(out))]
pd.set_option("display.width", 250)
print("found/false\n" + out.loc[[g for g in order if g in out.index]].to_string())
tails = pd.DataFrame({k: t.found_tails for k, t in tabs.items()})
print("\nburst tails found\n" + tails.loc[[g for g in order if g in tails.index]].round(2).T.to_string())
rej = pd.DataFrame({k: t.rej_shape for k, t in tabs.items()})
print("\nshare of planted spikes b fitted and rejected by the shape floor\n"
      + rej.loc[[g for g in order if g in rej.index]].round(2).T.to_string())
print("\nrun: median found, median false (plain units; all but similar); found >= 0.8 with false <= 0.1; "
      "window found range, mean |change| (median over the flat units)")
for k, t in tabs.items():
    p, ns = t[t.kind == "plain"], t[t.kind != "similar"]
    w = wins[k].pivot(index="gt", columns="window", values="found").loc[t.index[t.course == "flat"]]
    rng = (w.max(axis=1) - w.min(axis=1)).median()
    chg = w.diff(axis=1).abs().mean(axis=1).median()
    print(f"  {k:16s} plain {p.found.median():.3f} / {p.false.median():.3f}; not similar {ns.found.median():.3f} / "
          f"{ns.false.median():.3f}; good {int(((t.found >= 0.8) & (t.false <= 0.1)).sum())} of {len(t)}; "
          f"range {rng:.3f}, change {chg:.3f}")
if csv:
    pd.concat([t.reset_index().assign(run=k) for k, t in tabs.items()]).round(4).to_csv(csv, index=False)
    pd.concat([w.assign(run=k) for k, w in wins.items()]).round(4).to_csv(csv.replace(".csv", "_windows.csv"),
                                                                           index=False)
