"""A run's units: their properties, quality metrics, periodic locks, and source (the seed, the re-seed that
added them, or multi-unit). args: run_dir out_csv"""
import ast, re, sys, numpy as np, pandas as pd, spikeinterface as si
R = sys.argv[1]; out = sys.argv[2]
an = si.load_sorting_analyzer(R + "/analyzer.zarr", load_extensions=False)
s = an.sorting
props = pd.DataFrame({k: s.get_property(k) for k in s.get_property_keys() if s.get_property(k).ndim == 1}, index=s.unit_ids)
qm = an.get_extension("quality_metrics").get_data()
pl = pd.read_csv(R + "/periodic_locks.csv").set_index("unit_id")
df = props.join(qm, rsuffix="_qm")
df = df.join(pl.filter(like="lock_")[[c for c in pl.filter(like="lock_").columns if c not in df.columns]])
added = {u: f"reseed{w}" for w, lst in re.findall(r"reseed after window (\d+): \+\d+ units (\[.*\])",
                                                   open(R + "/ttm-sort.log").read())
         for u, _, _ in ast.literal_eval(lst)}
df["src"] = [("seed" if u < 2000 else added.get(u, "multi-unit")) for u in df.index]
df.index.name = "unit_id"
df.to_csv(out)
print(df.columns.tolist())
n = df.num_spikes
print("units", len(df), "spikes", int(n.sum()), "empty", int((n == 0).sum()), ">=1000", int((n >= 1000).sum()),
      "1-999", int(((n > 0) & (n < 1000)).sum()))
g = df[n >= 1000].groupby("group").size()
print("units >= 1000 per group:", g.to_dict(), "groups", len(g))
print(df[n < 1000][["group", "num_spikes", "src"]].to_string())
print("is_mua", df.is_mua.value_counts().to_dict() if "is_mua" in df else None)
for c in [c for c in df.columns if c.startswith("lock_")]:
    print(c, "max %.3f" % df[c].max(), "unit", df[c].idxmax())
