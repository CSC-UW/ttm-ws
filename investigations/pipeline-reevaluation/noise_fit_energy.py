"""What the choice of peel's noise estimator changes for the matcher: template energies against noise levels.

For each window with laser pulses and each of the given tetrodes, on the carry's whitened traces, the four noise fits
of noise_fit_census.py (window and in-pulse, each with "yule-walker", peelmatch's default up to 0.4.0, and with Burg's
method), and under each fit:
- the energy in peel's units (model.nu at the central shift) of each of the tetrode's bank templates for that window,
  scaled to trace units by each wire's MAD over the window fit's pieces, in total and wire by wire;
- the noise spectrum each fit implies, level^2 / |1 - sum ar_k exp(-i w k)|^2, as its geometric mean over
  300-3,000 Hz, over 5,000-7,000 Hz and over 7,000 Hz to Nyquist, wire by wire.
One row per window, tetrode, fit, estimator and template (energies), and one per window, tetrode, fit, estimator and
wire (spectra). A fit that fails gives no rows.
~/projects/ttm-ws/.venv/bin/python noise_fit_energy.py RUN OUT_PREFIX [--tetrodes 4 6 9 10 11] [--jobs 8]
Writes OUT_PREFIX_templates.csv and OUT_PREFIX_spectra.csv. (PYTHONPATH must reach peelmatch 0.4.0 or later.)"""
import argparse
import ast
import json
import pathlib

import numpy as np
import pandas as pd
import peelmatch
from joblib import Parallel, delayed
from peelmatch import kernel
from scipy import signal

from ttm import carry as cr

ROOT = pathlib.Path(__file__).resolve().parents[2]
PIECE, ONSET_MS, JITTER, EDGE = 4096, 15.0, 8, 8
BANDS = {"300-3000 Hz": (300.0, 3000.0), "5000-7000 Hz": (5000.0, 7000.0), "7000 Hz-Nyquist": (7000.0, None)}


def one(run, w, tetrodes):
    cpj = json.load(open(run / "carry_params.json"))
    inp = cpj["inputs"]
    params = cr.CarryParams(**{k: v for k, v in cpj["params"].items() if k in cr.CarryParams.__dataclass_fields__})
    drop = ast.literal_eval(inp["dropped_channels"]) if inp.get("dropped_channels") else []
    _, rec = cr._open(inp["binary"], np.load(inp["whitening"])["W"], drop)
    fs = rec.get_sampling_frequency()
    pulses = pathlib.Path(inp["pulses"])
    on, off = cr.read_pulses(pulses if pulses.is_absolute() else ROOT / pulses, fs)
    groups = np.asarray(rec.get_property("group")).astype(int)
    wf = int(params.window_s * fs)
    a, b = w * wf, min((w + 1) * wf, rec.get_num_frames())
    m = (on >= a) & (on < b)
    pon, poff = on[m], off[m]
    o15 = int(ONSET_MS * 1e-3 * fs)
    ranges = peelmatch.spread_pieces([(int(x0 + o15 - a), int(x1 - a)) for x0, x1 in zip(pon, poff)], len(pon), PIECE)
    bank = cr.Bank.load(run / "carry" / f"bankin_w{w:02d}.npz")
    freqs = np.linspace(0.0, fs / 2, 4097)
    rows_t, rows_s = [], []
    for tt in tetrodes:
        ch = np.flatnonzero(groups == tt - 1)
        sub = rec.frame_slice(a, b).select_channels(np.asarray(rec.channel_ids)[ch])
        gi = np.flatnonzero(bank.group == tt - 1)
        x = np.concatenate([sub.get_traces(start_frame=s, end_frame=e)
                            for s, e in peelmatch.matching._noise_pieces(sub, 60.0, 60)])
        mad = 1.4826 * np.median(np.abs(x - np.median(x, axis=0)), axis=0)
        T = bank.T[gi][:, :, : len(ch)].astype(np.float64) * mad[None, None, :]
        for fit, kw in (("window", dict(ar_pieces=60)), ("in-pulse", dict(ar_pieces=ranges))):
            for method in ("yule-walker", "burg"):
                try:
                    ar, lev, _ = peelmatch.fit_noise(sub, ar_method=method, **kw)
                except ValueError:
                    continue
                key = dict(window=w, tetrode=f"TT{tt}", fit=fit, method=method)
                for c in range(len(ch)):
                    _, h = signal.freqz([1.0], np.r_[1.0, -ar[c]], worN=freqs, fs=fs)
                    S = lev[c] ** 2 * np.abs(h) ** 2
                    rows_s.append(dict(key, wire=c + 1, level=float(lev[c]),
                                       **{band: float(np.exp(np.mean(np.log(S[(freqs >= lo) & (freqs <= (hi or fs))]))))
                                          for band, (lo, hi) in BANDS.items()}))
                if len(gi) == 0:
                    continue
                Wt = kernel.white_templates(T, lev, JITTER, ar=np.asarray(ar, np.float64), edge=EDGE)[:, JITTER // 2]
                per_wire = np.sum(Wt.astype(np.float64) ** 2, axis=2)
                for k, u in enumerate(bank.ids[gi]):
                    rows_t.append(dict(key, unit=int(u), energy=float(per_wire[k].sum()),
                                       **{f"energy{c + 1}": float(v) for c, v in enumerate(per_wire[k])}))
    return rows_t, rows_s


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("run")
    ap.add_argument("out_prefix")
    ap.add_argument("--tetrodes", type=int, nargs="+", default=[4, 6, 9, 10, 11])
    ap.add_argument("--jobs", type=int, default=8)
    args = ap.parse_args()
    run = pathlib.Path(args.run)
    cpj = json.load(open(run / "carry_params.json"))
    inp = cpj["inputs"]
    params = cr.CarryParams(**{k: v for k, v in cpj["params"].items() if k in cr.CarryParams.__dataclass_fields__})
    rec = cr.open_sorting_recording(inp["binary"])
    fs = rec.get_sampling_frequency()
    pulses = pathlib.Path(inp["pulses"])
    on, _ = cr.read_pulses(pulses if pulses.is_absolute() else ROOT / pulses, fs)
    wf = int(params.window_s * fs)
    wins = sorted({int(t // wf) for t in on if t < rec.get_num_frames()})
    print(f"peelmatch {peelmatch.__version__}; fs {fs}; windows {wins}; tetrodes {args.tetrodes}")
    out = Parallel(n_jobs=args.jobs)(delayed(one)(run, w, args.tetrodes) for w in wins)
    pd.DataFrame([r for o in out for r in o[0]]).to_csv(f"{args.out_prefix}_templates.csv", index=False)
    pd.DataFrame([r for o in out for r in o[1]]).to_csv(f"{args.out_prefix}_spectra.csv", index=False)


if __name__ == "__main__":
    main()
