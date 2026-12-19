"""Surrogate admissions against each unit's effective floor: the snr floor times the floor's sigma over
the unit's own sigma, measured either on the native piece ("piece": sigma_piece) or on the trace the
fits were made on ("trace": sigma_trace, which for a phase surrogate differs from the native piece's).
Per measure, bin of effective floor, kind of piece and trace: unit-pieces and accepted fits per
unit-second.

Usage: effective_bar.py PIECES.csv SURROGATES.csv OUT.csv [--floor 4.5]
"""
import argparse

import numpy as np
import pandas as pd

ap = argparse.ArgumentParser()
ap.add_argument("pieces")
ap.add_argument("surrogates")
ap.add_argument("out")
ap.add_argument("--floor", type=float, default=4.5)
a = ap.parse_args()
r = pd.read_csv(a.surrogates).merge(pd.read_csv(a.pieces)[["window", "kind"]], on="window")
edges = [0, 3.0, 3.5, 4.0, 4.5, 5.0, 5.5, np.inf]
parts = []
for against, col in (("piece", "sigma_piece"), ("trace", "sigma_trace")):
    q = r.assign(against=against, effective_bar=a.floor * r.sigma / r[col])
    q["bin"] = pd.cut(q.effective_bar, edges, right=False)
    parts.append(q)
q = pd.concat(parts)
g = q.groupby(["against", "trace", "bin", "kind"], observed=True).agg(
    unit_pieces=("unit", "size"), bars=("bar", lambda b: ",".join(sorted(set(b)))),
    accepted=("accepted", "sum"), unit_s=("seconds", "sum")).reset_index()
g["accepted_per_unit_s"] = g.accepted / g.unit_s
g["kind"] = pd.Categorical(g.kind, ["NREM", "REM", "Spont.Wake", "NOD.Wake"], ordered=True)
g = g.sort_values(["against", "trace", "bin", "kind"])
g.to_csv(a.out, index=False, float_format="%.4g")
pd.set_option("display.width", 200)
print(q.groupby(["against", "trace", "kind", "bar"]).effective_bar.median().unstack("bar").round(2).to_string())
print(g.to_string(index=False))
