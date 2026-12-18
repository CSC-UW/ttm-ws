"""A run sorted from a cleaned binary against main, over the cleaned binary's span.

Usage: ~/projects/ttm-ws/.venv/bin/python compare_cleaned.py MAIN_RUN CLEANED_RUN OUT_PREFIX

The cleaned binary starts at main's frame 0 and covers all of main's binary or its first hours. Main's spikes,
carry windows and window templates after the cleaned binary's last frame are left out, and so are main's units
with no spike before it. Columns as in ../pipeline-reevaluation/native_48h.py, computed over that span, and
per unit the locks of ttm.periodic.unit_locks with the signals and parameters of main's periodic_params.json.
Main's quality metrics are its analyzer's, over its whole binary. A main sorted without a pulse table has
in_pulse and onset NaN.
Writes OUT_PREFIX_tetrodes.csv and OUT_PREFIX_units.csv.
"""
import json
import pathlib
import sys

import numpy as np
import pandas as pd
import spikeinterface as si
from ttm import carry as cr
from ttm.periodic import PeriodicParams, PeriodicSignal, unit_locks

ROOT = pathlib.Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "investigations" / "pipeline-reevaluation"))
import native_48h as nv  # noqa: E402

COLS = ["run", "unit", "tetrode", "spikes", "rate_hz", "best_unit", "held", "back", "mua_held", "any_held",
        "lock_clock100", "lock_bursts20", "is_periodic", "in_pulse", "onset", "snr", "isi_violations_ratio",
        "isolation_distance"]


def truncate(X, n, nw):
    X["trains"] = {u: t[t < n] for u, t in X["trains"].items()}
    X["units"] = {u: g for u, g in X["units"].items() if X["trains"][u].size}
    X["matched"] = {u: [w for w in ws if w < nw] for u, ws in X["matched"].items()}
    X["banks"] = {u: {w: b for w, b in bk.items() if w < nw} for u, bk in X["banks"].items()}


def main():
    main_dir, clean_dir, prefix = sys.argv[1:4]
    A, B = nv.load(main_dir), nv.load(clean_dir)
    rec = si.load(B["inp"]["binary"])
    fs, n = rec.get_sampling_frequency(), rec.get_num_frames()
    wf = int(1800.0 * fs)
    nw = -(-n // wf)
    truncate(A, n, nw)
    pj = json.load(open(pathlib.Path(main_dir) / "periodic_params.json"))
    signals = [PeriodicSignal(**s) for s in pj["signals"]]
    params = PeriodicParams(**pj["params"])
    if A["inp"]["pulses"] != "None":
        pp = pathlib.Path(A["inp"]["pulses"])
        on, off = cr.read_pulses(pp if pp.is_absolute() else ROOT / pp, fs)
    else:
        on = off = np.zeros(0, np.int64)
    keep = off < n
    on, off = on[keep], off[keep]
    bad = cr.read_bad_periods(A["inp"]["bad_periods"], fs) if A["inp"]["bad_periods"] != "None" else {}
    bad = {g: [(a, min(b, n)) for a, b in iv if a < n] for g, iv in bad.items()}
    o10, p100 = int(nv.ONSET_MS * 1e-3 * fs), int(nv.POST_MS * 1e-3 * fs)

    spans = {}
    for g in set(A["units"].values()) | set(B["units"].values()):
        bg = nv.merge(bad.get(g, []))
        ok = ~(nv.inside(on, bg) | (np.searchsorted(bg[:, 0], on) != np.searchsorted(bg[:, 0], off + p100)))
        outside = nv.merge(list(zip(on, off + p100)) + [tuple(x) for x in bg])
        spans[g] = dict(in_pulse=nv.merge(zip(on[ok] + o10, off[ok])), onset=nv.merge(zip(on[ok], on[ok] + o10)),
                        excl=outside, t_out=(n - int(np.sum(outside[:, 1] - outside[:, 0]))) / fs)

    locks = {}
    for X in (A, B):
        rng = np.random.default_rng(params.seed)
        for u in sorted(X["trains"]):
            r = unit_locks(X["trains"][u], fs, signals, params, rng)
            r["is_periodic"] = any(r.get(f"lock_{s.name}", np.nan) >= params.threshold for s in signals)
            locks[X["name"], u] = r

    rows_t, rows_u = [], []
    for X in (A, B):
        for g in sorted(set(X["units"].values())):
            us = [u for u, gg in X["units"].items() if gg == g]
            m = X["muas"].get(g)
            rows_t.append(dict(run=X["name"], tetrode=f"TT{g + 1}", units=len(us),
                               periodic=sum(locks[X["name"], u]["is_periodic"] for u in us),
                               spikes_m=sum(X["trains"][u].size for u in us) / 1e6,
                               mua_m=X["trains"][m].size / 1e6 if m is not None else 0.0,
                               mua_periodic=bool(locks[X["name"], m]["is_periodic"]) if m is not None else False))
    for X, Y in ((A, B), (B, A)):
        for u, g in sorted(X["units"].items()):
            t = X["trains"][u]
            cnt = np.bincount(t // wf, minlength=nw)
            mw = np.asarray(X["matched"].get(u, range(nw)))
            row = dict(run=X["name"], unit=u, tetrode=f"TT{g + 1}", spikes=t.size, rate_hz=t.size / (n / fs),
                       windows_matched=int(mw.size), windows_empty=int(np.sum(cnt[mw] == 0)) if mw.size else 0)
            bk = X["banks"].get(u, {})
            if bk:
                ws = sorted(bk)
                row["cos_min_first"] = min(nv.cosine(bk[w], bk[ws[0]]) for w in ws)
            sp = spans[g]
            rate_out = np.sum(~nv.inside(t, sp["excl"])) / sp["t_out"]
            for k in ("in_pulse", "onset"):
                iv = sp[k]
                dur = np.sum(iv[:, 1] - iv[:, 0]) / fs
                row[k] = (np.sum(nv.inside(t, iv)) / dur) / rate_out if rate_out > 0 and dur > 0 else np.nan
            row["rate_out_hz"] = rate_out
            row.update(locks[X["name"], u])
            for c in nv.QM:
                row[c] = float(X["qm"].at[u, c]) if u in X["qm"].index and c in X["qm"] else np.nan
            best, anyhit = None, np.zeros(t.size, bool)
            for v, gg in Y["units"].items():
                if gg != g:
                    continue
                L, hit, back = nv.lag_share(t, Y["trains"][v])
                anyhit |= hit
                if best is None or hit.mean() > best[1]:
                    best = (v, float(hit.mean()), L, back)
            if best is not None:
                row.update(best_unit=best[0], best_lag=best[2], held=best[1], back=best[3])
            if g in Y["muas"]:
                _, hit, _ = nv.lag_share(t, Y["trains"][Y["muas"][g]])
                anyhit |= hit
                row["mua_held"] = float(hit.mean())
            row["any_held"] = float(anyhit.mean())
            rows_u.append(row)
        print(f"{X['name']} done", flush=True)

    T, U = pd.DataFrame(rows_t), pd.DataFrame(rows_u)
    T.to_csv(f"{prefix}_tetrodes.csv", index=False)
    U.round(5).to_csv(f"{prefix}_units.csv", index=False)
    pd.set_option("display.width", 250)
    pd.set_option("display.max_rows", 500)
    print(T.pivot(index="tetrode", columns="run", values=["units", "periodic", "spikes_m", "mua_m"]).round(3)
          .to_string())
    print(U[[c for c in COLS if c in U]].round(3).to_string(index=False))


if __name__ == "__main__":
    main()
