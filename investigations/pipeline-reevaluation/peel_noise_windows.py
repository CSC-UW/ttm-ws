"""How much peel's noise fit, made on the first 60 s of each 30-min window as the carry's per-tetrode matching
makes it, differs from a fit over the whole window, and what that does to the templates' size in peel's units.

For each window of a carry and each tetrode: estimate_ar (peel's kernel, order 12, quiet windows judged over the
tetrode's four wires together, as PeelMatch does at 8 channels or fewer) on the window's first 60 s of the
spatially whitened traces, and on 60 pieces of 1 s spread evenly over the window, concatenated. For each fit, the
templates the carry matched in that window (bankin_wNN) are put in peel's units (white_templates, 8-sample ramp)
and each one's size is the square root of its energy at the centre shift, in noise sd (the model's own snr).
Per template and window: the ratio of that size under the first-minute fit to the size under the spread fit, and
the per-channel ratio of the unpredicted noise sd. Writes a CSV per template and window.
~/projects/ttm-ws/.venv/bin/python peel_noise_windows.py RUN_DIR OUT_CSV [--windows A-B] [--groups 3,4]"""
import argparse
import ast
import json
import pathlib
import sys

sys.dont_write_bytecode = True

import numpy as np
import pandas as pd
import spikeinterface as si
from peelmatch import kernel as peel

P, JITTER, EDGE, FIRST_S, PIECES, PIECE_S = 12, 8, 8, 60.0, 60, 1.0


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("run")
    ap.add_argument("out_csv")
    ap.add_argument("--windows", default=None)
    ap.add_argument("--groups", default=None)
    a = ap.parse_args()
    run = pathlib.Path(a.run)
    cp = json.load(open(run / "carry_params.json"))
    inp = cp["inputs"]
    rec = si.load(inp["binary"])
    names = {str(c) for c in ast.literal_eval(inp.get("dropped_channels") or "[]")}
    drop = [c for c in rec.channel_ids if str(c) in names]
    rec = rec.remove_channels(drop) if drop else rec
    W = np.load(inp["whitening"])["W"]
    grp = np.asarray(rec.get_property("group")).astype(int)
    assert np.abs(W[grp[:, None] != grp[None, :]]).max() == 0, "whitening is not block diagonal by tetrode"
    fs = rec.get_sampling_frequency()
    wf = int(cp["params"]["window_s"] * fs)
    n_win = int(np.ceil(rec.get_num_frames() / wf))
    wins = range(n_win)
    if a.windows:
        w0, w1 = map(int, a.windows.split("-"))
        wins = range(w0, w1 + 1)
    rows = []
    for w in wins:
        f_in = run / "carry" / f"bankin_w{w:02d}.npz"
        if not f_in.exists():
            continue
        bk = np.load(f_in)
        ids, bgroup, T = bk["ids"], bk["group"], bk["T"]
        start, end = w * wf, min((w + 1) * wf, rec.get_num_frames())
        groups = sorted(set(bgroup.tolist()))
        if a.groups:
            groups = [g for g in groups if g in {int(x) for x in a.groups.split(",")}]
        for g in groups:
            idx = np.flatnonzero(grp == g)
            ch = np.asarray(rec.channel_ids)[idx]
            Wg = W[np.ix_(idx, idx)].astype(np.float32)

            def traces(s, e):
                return rec.get_traces(start_frame=int(s), end_frame=int(e), channel_ids=ch,
                                      return_in_uV=False).astype(np.float32) @ Wg

            first = traces(start, start + int(FIRST_S * fs))
            plen = int(PIECE_S * fs)
            starts = np.linspace(start, end - plen, PIECES).astype(np.int64)
            spread = np.concatenate([traces(s, s + plen) for s in starts])
            ar_f, sd_f, q_f = peel.estimate_ar(first, p=P)
            ar_s, sd_s, q_s = peel.estimate_ar(spread, p=P)
            k = np.flatnonzero(bgroup == g)
            Tg = T[k][:, :, :len(idx)].astype(np.float64)
            snr = {}
            for name, ar, sd in (("first", ar_f, sd_f), ("spread", ar_s, sd_s)):
                Wt = peel.white_templates(Tg, sd, jitter=JITTER, ar=ar, edge=EDGE)
                snr[name] = np.sqrt((Wt[:, JITTER // 2].astype(np.float64) ** 2).sum(axis=(1, 2)))
            for j, kk in enumerate(k):
                rows.append(dict(window=w, group=g, tetrode=f"TT{g + 1}", unit=int(ids[kk]),
                                 snr_first=snr["first"][j], snr_spread=snr["spread"][j],
                                 snr_ratio=snr["first"][j] / snr["spread"][j],
                                 sd_ratio_min=float((sd_f / sd_s).min()), sd_ratio_max=float((sd_f / sd_s).max()),
                                 quiet_first=q_f, quiet_spread=q_s))
        print(f"w{w:02d}: {len(groups)} tetrodes", flush=True)
    df = pd.DataFrame(rows)
    df.to_csv(a.out_csv, index=False)
    r = df.snr_ratio
    print(f"\n{len(df):,} template-windows: snr under the first-minute fit over snr under the spread fit, median "
          f"{r.median():.3f}, 5-95 % {r.quantile(0.05):.3f} to {r.quantile(0.95):.3f}, min {r.min():.3f}, max {r.max():.3f}")
    per = df.groupby("unit").snr_first.agg(lambda s: s.std() / s.mean())
    per_s = df.groupby("unit").snr_spread.agg(lambda s: s.std() / s.mean())
    print(f"per template, window-to-window coefficient of variation of snr: first-minute fit median {per.median():.3f}, "
          f"spread fit median {per_s.median():.3f}")


if __name__ == "__main__":
    main()
