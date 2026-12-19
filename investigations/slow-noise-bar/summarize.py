"""Per kind of piece, bar and trace: fits and accepted fits per second per tetrode, summed over the
tetrodes and pieces of that kind, and the accepted fits on each surrogate over those on the native
traces.

Usage: summarize.py PIECES.csv SURROGATES.csv OUT.csv
"""
import sys

import pandas as pd

pieces = pd.read_csv(sys.argv[1])
r = pd.read_csv(sys.argv[2]).merge(pieces[["window", "kind"]], on="window")
keys = ["kind", "bar", "trace"]
g = r.groupby(keys).agg(fits=("fits", "sum"), accepted=("accepted", "sum"), units=("unit", "size"))
g["tetrode_s"] = r.groupby(keys).apply(lambda x: x.groupby(["window", "tetrode"]).seconds.first().sum(),
                                       include_groups=False)
g["fits_per_s"] = g.fits / g.tetrode_s
g["accepted_per_s"] = g.accepted / g.tetrode_s
nat = g.xs("native", level="trace").accepted
g["over_native"] = g.accepted / nat.reindex(g.index.droplevel("trace")).to_numpy()
g = g.reset_index()
g["kind"] = pd.Categorical(g.kind, ["NREM", "REM", "Spont.Wake", "NOD.Wake"], ordered=True)
g = g.sort_values(["trace", "kind", "bar"])
g.to_csv(sys.argv[3], index=False, float_format="%.4g")
print(g.to_string(index=False))
