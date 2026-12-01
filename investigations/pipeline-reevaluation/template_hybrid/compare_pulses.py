"""Side by side: score_pulses.py's results for several runs of the template hybrid (pulse_score.csv,
pulse_score_silent.csv and pulse_score_real.csv in each run directory). Per run and driven unit: found for the first
three and for the half-size spikes, false in pulses, the share of half-size spikes with no fit and taken by another
unit; per run: the mean in-pulse rate of the silent units' best units and the median in-pulse over outside rate of
the real units.
With --csv PATH, also writes the rows to PATH, in the columns of results_pulses.csv (label is the run's name).
~/projects/ttm-ws/.venv/bin/python compare_pulses.py [--csv PATH] NAME=RUN_DIR [NAME=RUN_DIR ...]"""
import sys

import pandas as pd

args = sys.argv[1:]
csv = None
if "--csv" in args:
    i = args.index("--csv")
    csv = args[i + 1]
    del args[i:i + 2]
runs = dict(a.split("=", 1) for a in args)
rows, per_run = [], []
for k, v in runs.items():
    p = pd.read_csv(f"{v}/pulse_score.csv")
    silent = pd.read_csv(f"{v}/pulse_score_silent.csv").set_index("gt").hz
    real = pd.read_csv(f"{v}/pulse_score_real.csv").in_out
    p = p.assign(run=k, label=k, silent_hz_mean=silent.mean(), real_in_out_median=real.median())
    rows.append(p)
    per_run.append(dict(run=k, silent_hz_mean=silent.mean(), silent_hz_max=silent.max(), silent_max_gt=silent.idxmax(),
                        real_units=len(real), real_in_out_median=real.median()))
df = pd.concat(rows, ignore_index=True)
pd.set_option("display.width", 250)
print(df.pivot(index="run", columns="gt", values=["found_first", "found_half", "half_no_fit", "false_in_pulse"])
      .loc[list(runs)].round(3).to_string())
print("\n" + pd.DataFrame(per_run).set_index("run").round(3).to_string())
if csv:
    cols = ["run", "label", "gt", "tetrode", "mad", "best", "pulses", "planted_first", "planted_half", "found_first",
            "found_half", "false_in_pulse", "half_rej_1", "half_rej_2", "half_rej_3", "half_rej_5", "half_no_fit",
            "half_taken_other", "silent_hz_mean", "real_in_out_median"]
    df[[c for c in cols if c in df.columns]].round(4).to_csv(csv, index=False)
