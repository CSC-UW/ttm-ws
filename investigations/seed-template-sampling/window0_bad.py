"""Seconds of each tetrode's bad periods inside window 0 (the seed window, 0 to 1800 s). args: session directories"""
import sys, numpy as np, polars as pl
for s in sys.argv[1:]:
    df = pl.read_csv(f"{s}/bad_periods/bad_periods.csv")
    ov = (pl.min_horizontal(pl.col("end_s"), pl.lit(1800.0)) - pl.max_horizontal(pl.col("start_s"), pl.lit(0.0))).clip(0)
    per = df.with_columns(ov.alias("s")).filter(pl.col("s") > 0).group_by("tetrode").agg(pl.col("s").sum()).sort("tetrode")
    print(s, dict(per.iter_rows()) or "none")
