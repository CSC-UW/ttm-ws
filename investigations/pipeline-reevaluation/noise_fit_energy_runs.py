"""Template energies under peel's two noise estimators in a carry that matched with peel, on the noise fits it made.

Those carries (peel_matcher.py) fitted each tetrode's noise on the first 60 s of each window with peel's default
estimator. For each window of RUN and each tetrode: that fit and Burg's method on the same samples (peelmatch 0.4.0),
each wire's noise spectrum as its geometric mean over 300-3,000 Hz, and the energy in peel's units (centre shift,
8-sample ramp) of the run's bank templates for that window (bankin_wNN), scaled by each wire's MAD over the 60 s.
One row per window, tetrode, estimator and wire (unit -1) or template. Prints the ratios Burg / default.
~/projects/ttm-ws/.venv/bin/python noise_fit_energy_runs.py RUN OUT.csv  (PYTHONPATH must reach peelmatch 0.4.0)"""
import json, ast, pathlib, sys
import numpy as np, pandas as pd, peelmatch
from peelmatch import kernel
from scipy import signal
from joblib import Parallel, delayed
from ttm import carry as cr
run = pathlib.Path(sys.argv[1]); out = sys.argv[2]
def one(w):
    cpj = json.load(open(run / "carry_params.json")); inp = cpj["inputs"]
    params = cr.CarryParams(**{k: v for k, v in cpj["params"].items() if k in cr.CarryParams.__dataclass_fields__})
    drop = ast.literal_eval(inp["dropped_channels"]) if inp.get("dropped_channels") else []
    _, rec = cr._open(inp["binary"], np.load(inp["whitening"])["W"], drop)
    fs = rec.get_sampling_frequency(); groups = np.asarray(rec.get_property("group")).astype(int)
    wf = int(params.window_s * fs); a = w * wf; b = min(a + int(60 * fs), rec.get_num_frames())
    bank = cr.Bank.load(run / "carry" / f"bankin_w{w:02d}.npz")
    freqs = np.linspace(0, fs / 2, 4097); rows = []
    for g in sorted(set(groups.tolist())):
        ch = np.flatnonzero(groups == g)
        sub = rec.frame_slice(a, b).select_channels(np.asarray(rec.channel_ids)[ch])
        x = sub.get_traces(); mad = 1.4826 * np.median(np.abs(x - np.median(x, axis=0)), axis=0)
        gi = np.flatnonzero(bank.group == g)
        T = bank.T[gi][:, :, :len(ch)].astype(np.float64) * mad[None, None, :]
        for method in ("yule-walker", "burg"):
            ar, lev, _ = peelmatch.fit_noise(sub, ar_seconds=60.0, ar_pieces=1, ar_method=method)
            sb = []
            for c in range(len(ch)):
                _, h = signal.freqz([1.0], np.r_[1.0, -ar[c]], worN=freqs, fs=fs)
                S_ = lev[c] ** 2 * np.abs(h) ** 2
                sb.append(np.exp(np.mean(np.log(S_[(freqs >= 300) & (freqs <= 3000)]))))
            Wt = kernel.white_templates(T, lev, 8, ar=np.asarray(ar, np.float64), edge=8)[:, 4] if len(gi) else None
            for c in range(len(ch)):
                rows.append(dict(window=w, tetrode=f"TT{g+1}", method=method, wire=c+1, level=float(lev[c]), band=float(sb[c]), unit=-1, energy=np.nan))
            if Wt is not None:
                e = (Wt.astype(np.float64) ** 2).sum(axis=(1, 2))
                for k, u in enumerate(bank.ids[gi]):
                    rows.append(dict(window=w, tetrode=f"TT{g+1}", method=method, wire=0, level=np.nan, band=np.nan, unit=int(u), energy=float(e[k])))
    return rows
cpj = json.load(open(run / "carry_params.json"))
nw = len(list((run / "carry").glob("bankin_w*.npz")))
res = Parallel(n_jobs=12)(delayed(one)(w) for w in range(nw))
df = pd.DataFrame([r for o in res for r in o]); df.to_csv(out, index=False)
s = df[df.unit == -1]; y = s[s.method == "yule-walker"].set_index(["window", "tetrode", "wire"]); bb = s[s.method == "burg"].set_index(["window", "tetrode", "wire"])
r = (bb.band / y.band); print("spike-band spectrum burg/default: median %.3f range %.3f-%.3f" % (r.median(), r.min(), r.max()))
print("worst wires:\n", r.sort_values().head(4).round(3).to_string(), "\n", r.sort_values().tail(4).round(3).to_string())
t = df[df.unit >= 0]; y = t[t.method == "yule-walker"].set_index(["window", "tetrode", "unit"]).energy; bb = t[t.method == "burg"].set_index(["window", "tetrode", "unit"]).energy
r = bb / y; print("template energy burg/default: median %.3f, 5-95%% %.3f-%.3f, range %.3f-%.3f, n %d" % (r.median(), *np.percentile(r, [5, 95]), r.min(), r.max(), len(r)))
print("by tetrode range:\n", r.groupby(level="tetrode").agg(["min", "max"]).round(3).to_string())
