"""SpikeInterface's noise_cutoff and noise_ratio on the sorted units of one analyzer, as stored and recomputed on
these amplitude sets, all inside the unit's quality-metric periods:

all     the analyzer's spike_amplitudes, sign-flipped when the unit's median is negative (as the metric does)
pos     the same, above 0
iso1    the same, for spikes with no spike of another unit of the tetrode (sorted or multi-unit) within 1 ms
        (30 samples)
iso2    the same within 2 ms (60 samples)
carry5  the carry's fitted amplitude a of the same spikes, at most 5 times the unit's median a (a few fits
        have a up to millions of times the median and would set the histogram's range)

and, as a test of whether the metric sees a known cut, for N = 10, 20 and 30:

cutN        all, without the spikes below the unit's Nth percentile of a
cutN_carry5 carry5 of the same spikes
randN       all, without a random N % of the spikes (seed 0)

For each set: the metric pair, the number of low-region bins (upper edge at or below the 10th percentile), the
10th percentile, minimum and bin width over the unit's median, and the low and reference bin statistics.

Arguments: experiment, output folder."""
import glob
import sys
import warnings

import numpy as np
import pandas as pd
import spikeinterface as si

TD = "/nvme/neuropixels/tetrode_data"
S = {"TTM-003-48H": "2026-10-20_09-02-12", "TTM-003-48H-2": "2026-11-03_09-01-38"}
EXP, OUT = sys.argv[1], sys.argv[2]
LOWQ, HIGHQ, NB = 0.1, 0.25, 100


def nc(x):
    n, e = np.histogram(x, bins=NB)
    lo = np.flatnonzero(e[1:] <= np.quantile(x, LOWQ))
    hi = np.flatnonzero(e[:-1] >= np.quantile(x, 1 - HIGHQ))
    r = {"n": int(x.size), "low_bins": int(lo.size), "high_bins": int(hi.size), "max_bin": int(n.max())}
    r["mean_low"] = float(n[lo].mean()) if lo.size else np.nan
    r["mean_high"] = float(n[hi].mean()) if hi.size else np.nan
    r["std_high"] = float(n[hi].std()) if hi.size else np.nan
    r["ratio"] = r["mean_low"] / r["max_bin"]
    r["cutoff"] = (r["mean_low"] - r["mean_high"]) / r["std_high"] if hi.size > 1 and r["std_high"] > 0 else np.nan
    med = np.median(x)
    r["q10_rel"], r["min_rel"], r["max_rel"], r["bin_rel"] = np.quantile(x, LOWQ) / med, x.min() / med, x.max() / med, (e[1] - e[0]) / med
    return r


ses = S[EXP]
run = f"{TD}/{ses}/sortings_carry/main"
a = si.load_sorting_analyzer(f"{run}/analyzer.zarr")
s = a.sorting
ids = np.asarray(s.unit_ids)
mua = np.asarray(s.get_property("is_mua"))
grp = np.asarray(s.get_property("group")).astype(int)
qx = a.get_extension("quality_metrics")
qm = qx.get_data()
assert qx.params["metric_params"]["noise_cutoff"] == {"high_quantile": HIGHQ, "low_quantile": LOWQ, "n_bins": NB}
per = np.asarray(qx.params["periods"], dtype=np.int64)
sv = s.to_spike_vector()
fr_all, ui_all = sv["sample_index"].astype(np.int64), sv["unit_index"]
amps = a.get_extension("spike_amplitudes").get_data().astype(np.float64)

key = ids[ui_all].astype(np.int64) << 40 | fr_all
korder = np.argsort(key, kind="stable")
ksorted = key[korder]
ca = np.full(key.size, np.nan)
for f in sorted(glob.glob(f"{run}/carry/spikes_w*.npz")):
    z = np.load(f)
    acc = z["reason"] == 0
    wk = z["unit"][acc].astype(np.int64) << 40 | z["frame"][acc].astype(np.int64)
    j = np.clip(np.searchsorted(ksorted, wk), 0, ksorted.size - 1)
    hit = ksorted[j] == wk
    ca[korder[j[hit]]] = z["a"][acc][hit]
srt = ~mua[ui_all]
print(EXP, "carry amplitudes matched for", round(float(np.isfinite(ca[srt]).mean()), 6), "of the sorted units' spikes", flush=True)
rng = np.random.default_rng(0)

frames_by_group = {g: np.sort(fr_all[np.isin(ui_all, np.flatnonzero(grp == g))]) for g in np.unique(grp)}
rows = []
for k in np.flatnonzero(~mua):
    u, g = ids[k], grp[k]
    m = ui_all == k
    fr, x, c = fr_all[m], amps[m], ca[m]
    iv = per[per[:, 3] == k]
    inp = np.zeros(fr.size, bool)
    for _, st, en, _ in iv:
        inp |= (fr >= st) & (fr < en)
    if np.median(x[inp]) < 0:
        x = -x
    fg = frames_by_group[g]
    near = {}
    for name, d in (("iso1", 30), ("iso2", 60)):
        cnt = np.searchsorted(fg, fr + d, "right") - np.searchsorted(fg, fr - d, "left")
        own = np.searchsorted(fr, fr + d, "right") - np.searchsorted(fr, fr - d, "left")
        near[name] = cnt - own > 0
    sets = {"all": inp, "pos": inp & (x > 0), "iso1": inp & ~near["iso1"], "iso2": inp & ~near["iso2"]}
    base = {"exp": EXP, "unit": int(u), "tetrode": int(g) + 1, "stored_cutoff": float(qm.loc[u, "noise_cutoff"]),
            "stored_ratio": float(qm.loc[u, "noise_ratio"]), "carry_matched": float(np.isfinite(c[inp]).mean())}
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        for name, sel in sets.items():
            rows.append({**base, "set": name, **nc(x[sel])})
        ok = inp & np.isfinite(c)
        c5 = ok & (c <= 5 * np.median(c[ok]))
        rows.append({**base, "set": "carry5", **nc(c[c5])})
        for n in (10, 20, 30):
            keep = c >= np.percentile(c[ok], n)
            rows.append({**base, "set": f"cut{n}", **nc(x[inp & keep])})
            rows.append({**base, "set": f"cut{n}_carry5", **nc(c[c5 & keep])})
            rows.append({**base, "set": f"rand{n}", **nc(x[inp & (rng.random(x.size) >= n / 100)])})
d = pd.DataFrame(rows)
d.to_csv(f"{OUT}/noise_cutoff_check_{EXP}.csv", index=False)
w = d[d.set == "all"]
print(EXP, "recomputed vs stored, max abs difference: cutoff", float((w.cutoff - w.stored_cutoff).abs().max()),
      "ratio", float((w.ratio - w.stored_ratio).abs().max()))
pd.set_option("display.width", 250)
print(d.groupby("set")[["cutoff", "ratio", "low_bins", "q10_rel", "min_rel", "max_rel", "bin_rel", "mean_low", "n"]].median().round(4).to_string())
