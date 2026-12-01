"""Two ttm-sort runs of one session on the same binary side by side, on the native data.

Per run and tetrode: sorted units, their spikes and the multi-unit unit's events, in millions.
Per sorted unit of each run (multi-unit units are only a target):
- spikes and rate over the session; of the carry's windows it was matched in (bankin_wNN.npz), those with no
  spike and those with under a tenth of its median count over them; the cosine of its carry template
  (bank_wNN.npz) in its last window to that in its first, and the smallest over its windows;
- the analyzer's quality metrics;
- pulses not overlapping the tetrode's bad periods: rate from 10 ms after onset to offset ("in_pulse") and from
  onset to 10 ms after it ("onset"), each over the rate outside onset to offset plus 100 ms and outside the
  tetrode's bad periods;
- against each unit of the other run on the same tetrode, sorted or multi-unit: the lag (-15 to 15 samples) at which
  most of its spikes have a spike of that unit within 2 samples, and the share of its spikes with one within 5
  samples of that lag. Reported: the sorted unit with the largest share, that share ("held") and the share of that
  unit's spikes within 5 samples of one of its own ("back"); the multi-unit unit's share; the share any of them
  holds.
Per unit and window: spikes (OUT_PREFIX_windows.csv).
~/projects/ttm-ws/.venv/bin/python native_48h.py RUN_A RUN_B OUT_PREFIX
Writes OUT_PREFIX_tetrodes.csv, OUT_PREFIX_units.csv and OUT_PREFIX_windows.csv."""
import glob
import json
import pathlib
import sys

import numpy as np
import pandas as pd
import spikeinterface as si
from ttm import carry as cr

ROOT = pathlib.Path(__file__).resolve().parents[2]
SEARCH, COARSE, TOL = 15, 2, 5
ONSET_MS, POST_MS = 10.0, 100.0
QM = ["snr", "amplitude_median", "isi_violations_ratio", "rp_contamination", "sliding_rp_violation",
      "presence_ratio", "firing_range", "sd_ratio", "isolation_distance", "l_ratio", "d_prime", "silhouette",
      "sync_spike_2"]


def signed(s, t):
    i = np.clip(np.searchsorted(s, t), 1, s.size - 1)
    lo, hi = s[i - 1] - t, s[i] - t
    return np.where(np.abs(lo) <= np.abs(hi), lo, hi)


def near(s, t):
    return np.abs(signed(s, t))


def lag_share(t, s):
    """Lag, mask over t of spikes with a spike of s within TOL of it, share of s within TOL of t."""
    if t.size == 0 or s.size < 2:
        return 0, np.zeros(t.size, bool), 0.0
    d = signed(s, t)
    d = d[np.abs(d) <= SEARCH + COARSE]
    if d.size == 0:
        return 0, np.zeros(t.size, bool), 0.0
    h = np.bincount(d + SEARCH + COARSE, minlength=2 * (SEARCH + COARSE) + 1)
    L = int(np.argmax(np.convolve(h, np.ones(2 * COARSE + 1), mode="valid"))) - SEARCH
    return L, near(s, t + L) <= TOL, float(np.mean(near(t, s - L) <= TOL)) if t.size > 1 else 0.0


def merge(iv):
    iv = sorted((int(a), int(b)) for a, b in iv if b > a)
    out = []
    for a, b in iv:
        if out and a <= out[-1][1]:
            out[-1][1] = max(out[-1][1], b)
        else:
            out.append([a, b])
    return np.array(out, np.int64).reshape(-1, 2)


def inside(t, iv):
    if len(iv) == 0:
        return np.zeros(t.size, bool)
    i = np.searchsorted(iv[:, 0], t, side="right") - 1
    return (i >= 0) & (t < iv[np.clip(i, 0, None), 1])


def load(run):
    run = pathlib.Path(run)
    inp = json.load(open(run / "carry_params.json"))["inputs"]
    s = si.load(run / "sorting_mua")
    mua = np.asarray(s.get_property("is_mua")).astype(bool)
    grp = np.asarray(s.get_property("group")).astype(int)
    trains = {int(u): np.sort(s.get_unit_spike_train(u)).astype(np.int64) for u in s.unit_ids}
    units = {int(u): int(g) for u, g, m in zip(s.unit_ids, grp, mua) if not m}
    muas = {int(g): int(u) for u, g, m in zip(s.unit_ids, grp, mua) if m}
    an = si.load_sorting_analyzer(run / "analyzer.zarr", load_extensions=False)
    qm = an.load_extension("quality_metrics").get_data()
    qm.index = qm.index.astype(int)
    matched = {}
    for f in sorted(glob.glob(str(run / "carry" / "bankin_w*.npz"))):
        for u in np.load(f)["ids"]:
            matched.setdefault(int(u), []).append(int(pathlib.Path(f).stem[8:]))
    banks = {}
    for f in sorted(glob.glob(str(run / "carry" / "bank_w*.npz"))):
        b = np.load(f)
        w = int(pathlib.Path(f).stem[6:])
        for k, u in enumerate(b["ids"]):
            banks.setdefault(int(u), {})[w] = b["T"][k].astype(np.float64).ravel()
    return dict(name=run.name, inp=inp, trains=trains, units=units, muas=muas, qm=qm, banks=banks, matched=matched)


def cosine(x, y):
    return float(x @ y / np.sqrt((x @ x) * (y @ y)))


def main():
    a_dir, b_dir, prefix = sys.argv[1:4]
    A, B = load(a_dir), load(b_dir)
    if A["inp"]["binary"] != B["inp"]["binary"]:
        raise SystemExit(f"different binaries: {A['inp']['binary']} and {B['inp']['binary']}")
    rec = si.load(A["inp"]["binary"])
    fs, n = rec.get_sampling_frequency(), rec.get_num_frames()
    wf = int(1800.0 * fs)
    nw = -(-n // wf)
    pp = pathlib.Path(A["inp"]["pulses"])
    on, off = cr.read_pulses(pp if pp.is_absolute() else ROOT / pp, fs)
    bad = cr.read_bad_periods(A["inp"]["bad_periods"], fs) if A["inp"]["bad_periods"] != "None" else {}
    o10, p100 = int(ONSET_MS * 1e-3 * fs), int(POST_MS * 1e-3 * fs)

    spans = {}
    for g in set(A["units"].values()) | set(B["units"].values()):
        bg = merge(bad.get(g, []))
        ok = ~(inside(on, bg) | (np.searchsorted(bg[:, 0], on) != np.searchsorted(bg[:, 0], off + p100)))
        outside = merge(list(zip(on, off + p100)) + [tuple(x) for x in bg])
        spans[g] = dict(in_pulse=merge(zip(on[ok] + o10, off[ok])), onset=merge(zip(on[ok], on[ok] + o10)),
                        excl=outside, t_out=(n - int(np.sum(outside[:, 1] - outside[:, 0]))) / fs)

    rows_t, rows_u, rows_w = [], [], []
    for X in (A, B):
        for g in sorted(set(X["units"].values())):
            us = [u for u, gg in X["units"].items() if gg == g]
            m = X["muas"].get(g)
            rows_t.append(dict(run=X["name"], tetrode=f"TT{g + 1}", units=len(us),
                               spikes_m=sum(X["trains"][u].size for u in us) / 1e6,
                               mua_m=X["trains"][m].size / 1e6 if m is not None else 0.0))
    for X, Y in ((A, B), (B, A)):
        for u, g in sorted(X["units"].items()):
            t = X["trains"][u]
            cnt = np.bincount(t // wf, minlength=nw)
            mw = np.asarray(X["matched"].get(u, range(nw)))
            med = np.median(cnt[mw]) if mw.size else 0
            row = dict(run=X["name"], unit=u, tetrode=f"TT{g + 1}", spikes=t.size, rate_hz=t.size / (n / fs),
                       windows_matched=int(mw.size), windows_empty=int(np.sum(cnt[mw] == 0)),
                       windows_low=int(np.sum(cnt[mw] < 0.1 * med)),
                       first_window=int(np.argmax(cnt > 0)) if t.size else -1,
                       last_window=int(nw - 1 - np.argmax(cnt[::-1] > 0)) if t.size else -1)
            bk = X["banks"].get(u, {})
            if bk:
                ws = sorted(bk)
                row["cos_last_first"] = cosine(bk[ws[-1]], bk[ws[0]])
                row["cos_min_first"] = min(cosine(bk[w], bk[ws[0]]) for w in ws)
            sp = spans[g]
            rate_out = np.sum(~inside(t, sp["excl"])) / sp["t_out"]
            for k in ("in_pulse", "onset"):
                iv = sp[k]
                dur = np.sum(iv[:, 1] - iv[:, 0]) / fs
                row[k] = (np.sum(inside(t, iv)) / dur) / rate_out if rate_out > 0 and dur > 0 else np.nan
            row["rate_out_hz"] = rate_out
            for c in QM:
                row[c] = float(X["qm"].at[u, c]) if u in X["qm"].index and c in X["qm"] else np.nan
            best, anyhit = None, np.zeros(t.size, bool)
            for v, gg in Y["units"].items():
                if gg != g:
                    continue
                L, hit, back = lag_share(t, Y["trains"][v])
                anyhit |= hit
                if best is None or hit.mean() > best[1]:
                    best = (v, float(hit.mean()), L, back)
            if best is not None:
                row.update(best_unit=best[0], best_lag=best[2], held=best[1], back=best[3])
            if g in Y["muas"]:
                _, hit, _ = lag_share(t, Y["trains"][Y["muas"][g]])
                anyhit |= hit
                row["mua_held"] = float(hit.mean()) if t.size else np.nan
            row["any_held"] = float(anyhit.mean()) if t.size else np.nan
            rows_u.append(row)
            rows_w += [dict(run=X["name"], unit=u, window=w, spikes=int(c)) for w, c in enumerate(cnt)]
        print(f"{X['name']} done", flush=True)

    T, U = pd.DataFrame(rows_t), pd.DataFrame(rows_u)
    T.to_csv(f"{prefix}_tetrodes.csv", index=False)
    U.round(5).to_csv(f"{prefix}_units.csv", index=False)
    pd.DataFrame(rows_w).to_csv(f"{prefix}_windows.csv", index=False)
    pd.set_option("display.width", 250)
    pd.set_option("display.max_rows", 500)
    print(T.pivot(index="tetrode", columns="run", values=["units", "spikes_m", "mua_m"]).round(3).to_string())
    cols = ["run", "unit", "tetrode", "spikes", "rate_hz", "best_unit", "held", "back", "mua_held", "any_held",
            "windows_matched", "windows_empty", "cos_min_first", "in_pulse", "onset", "snr", "isi_violations_ratio",
            "isolation_distance"]
    print(U[[c for c in cols if c in U]].round(3).to_string(index=False))


if __name__ == "__main__":
    main()
