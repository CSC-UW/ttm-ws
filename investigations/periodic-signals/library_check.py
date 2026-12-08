"""ttm.periodic_subtraction against the cleaned binary clean_binary.py wrote, on chosen 60 s blocks.

For each block: the store preprocessed as `main`'s binary stage did (its wire timing, without the
manifest's bad channels), rounded, against `main/binary` (the preprocessing alone), and with the
manifest's signals subtracted by PeriodicSubtractionRecording (bursts found on the raw store, the
experiment's bad periods), rounded, against CLEANED_BINARY. Per block and tetrode: the largest absolute
difference and the share of samples that differ, in counts.
~/projects/ttm-ws/.venv/bin/python library_check.py EXPERIMENT CLEANED_BINARY OUT_CSV BLOCK_START_S [...]
    [--no-bad-periods]"""
import argparse

import numpy as np
import pandas as pd
import spikeinterface as si
from _session import session
from ttm import carry as cr
from ttm.periodic_subtraction import PeriodicSubtractionRecording


def main(a):
    exp, raw, pp, signals = session(a.experiment)
    run = exp.sorting_dir("main", subdir="sortings_carry")
    bad_path = exp.bad_periods_dir / "bad_periods.csv"
    bad = {} if a.no_bad_periods else cr.read_bad_periods(bad_path, pp.get_sampling_frequency())
    sub = PeriodicSubtractionRecording(pp, raw, signals, bad_periods=bad)
    main_bin = si.load(run / "binary")
    cleaned = si.load(a.cleaned)
    groups = np.asarray(pp.get_property("group")).astype(int)
    fs = pp.get_sampling_frequency()
    rows = []
    for t in a.blocks:
        b0 = int(t * fs) // sub.block_frames * sub.block_frames
        b1 = b0 + sub.block_frames
        x = pp.get_traces(start_frame=b0, end_frame=b1)
        y = sub.get_traces(start_frame=b0, end_frame=b1)
        r = lambda v: np.clip(np.round(v), -32768, 32767)
        ref_pre = main_bin.get_traces(start_frame=b0, end_frame=b1, return_in_uV=False).astype(np.float64)
        ref_cln = cleaned.get_traces(start_frame=b0, end_frame=b1, return_in_uV=False).astype(np.float64)
        d_pre = r(x) - ref_pre
        d_cln = r(y) - ref_cln
        removed = ref_pre - ref_cln
        for g in np.unique(groups):
            c = groups == g
            rows.append({"block_start_s": b0 / fs, "tetrode": f"TT{g + 1}",
                         "bad_s": sum(min(e, b1) - max(s, b0) for s, e in bad.get(int(g), []) if e > b0 and s < b1) / fs,
                         "pre_max_abs": np.abs(d_pre[:, c]).max(), "pre_share": (d_pre[:, c] != 0).mean(),
                         "clean_max_abs": np.abs(d_cln[:, c]).max(), "clean_share": (d_cln[:, c] != 0).mean(),
                         "clean_rms": np.sqrt((d_cln[:, c] ** 2).mean()),
                         "removed_rms": np.sqrt((removed[:, c] ** 2).mean())})
        print(f"block at {b0 / fs:.0f} s done", flush=True)
    df = pd.DataFrame(rows)
    df.to_csv(a.out, index=False)
    print(df.round(4).to_string(index=False))


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("experiment"); ap.add_argument("cleaned"); ap.add_argument("out")
    ap.add_argument("blocks", nargs="+", type=float)
    ap.add_argument("--no-bad-periods", action="store_true")
    main(ap.parse_args())
