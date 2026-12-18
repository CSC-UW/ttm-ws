"""Seconds of each tetrode's bad periods inside 1800 s windows of a session. args: session_dir window,window,..."""
import sys, polars as pl
df = pl.read_csv(f"{sys.argv[1]}/bad_periods/bad_periods.csv")
for w in map(int, sys.argv[2].split(",")):
    a, b = w * 1800.0, (w + 1) * 1800.0
    ov = (pl.min_horizontal(pl.col("end_s"), pl.lit(b)) - pl.max_horizontal(pl.col("start_s"), pl.lit(a))).clip(0)
    per = df.with_columns(ov.alias("s")).filter(pl.col("s") > 0).group_by("tetrode").agg(pl.col("s").sum()).sort("tetrode")
    print(f"w{w}:", {t: round(s, 1) for t, s in per.iter_rows()} or "none")
