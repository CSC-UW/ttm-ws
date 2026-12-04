"""Figures for the comparison page of t45s45 against main on TTM-003-48H (writes PNGs and meta.json to OUT).
Figures comparing t45s45's new and split units with main's on 48H: template, ACG, amplitude over time."""
import json
import numpy as np, pandas as pd, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import spikeinterface as si

OUT = "/tmp/claude-295375638/-Users-gfindlay-ad-wisc-edu-projects-ttm-ws/e980bd61-79fb-4043-a37f-61959b628a69/scratchpad/seed_page"
R = "/nvme/neuropixels/tetrode_data/2026-10-20_09-02-12/sortings_carry"
U = pd.read_csv("/Users/gfindlay@ad.wisc.edu/projects/ttm-ws/investigations/pipeline-reevaluation/results_native_48h_t45s45_units.csv")
dead, weak = {"TT3", "TT13", "TT14"}, {"TT1", "TT2", "TT9", "TT16"}
U["clear"] = ~U.tetrode.isin(dead | weak)


def cls(r):
    if r.held >= 0.7 and r.back >= 0.7: return "same"
    if r.held >= 0.5 and r.back < 0.7: return "part"
    if r.any_held < 0.3: return "new"
    return "mixed"


U["cls"] = U.apply(cls, axis=1)
T = U[(U.run == "t45s45") & U.clear]
M = U[U.run == "main"].set_index("unit")

runs = {}
for run in ("main", "t45s45"):
    a = si.load_sorting_analyzer(f"{R}/{run}/analyzer.zarr", load_extensions=False)
    tpl = a.get_extension("templates").get_data(operator="average")
    ccg, bins = a.get_extension("correlograms").get_data()
    sv = a.sorting.to_spike_vector()
    amp = a.get_extension("spike_amplitudes").get_data()
    grp = np.asarray(a.rec_attributes["properties"]["group"]).astype(int)
    runs[run] = dict(ids=list(a.unit_ids), tpl=tpl, ccg=ccg, bins=bins, sv=sv, amp=amp, grp=grp,
                     fs=a.sampling_frequency, ugrp=a.sorting.get_property("group"))
    print(run, "loaded", flush=True)


def unit(run, uid):
    d = runs[run]
    i = d["ids"].index(uid)
    ch = np.flatnonzero(d["grp"] == d["ugrp"][i])
    m = d["sv"]["unit_index"] == i
    t = d["sv"]["sample_index"][m] / d["fs"] / 3600
    a = d["amp"][m]
    rng = np.random.default_rng(0)
    k = rng.choice(t.size, min(15000, t.size), replace=False) if t.size else np.array([], int)
    return dict(tpl=d["tpl"][i][:, ch], acg=d["ccg"][i, i], bins=d["bins"], t=t[k], a=a[k])


def cos(x, y):
    return float((x * y).sum() / np.sqrt((x ** 2).sum() * (y ** 2).sum()))


def row_label(run, uid, extra=""):
    r = U[(U.run == run) & (U.unit == uid)].iloc[0]
    return extra + (f"{run} {uid}\n{r.spikes / 1e6:.2f} M spikes, {r.rate_hz:.1f} Hz\nsnr {r.snr:.1f}, isi viol {r.isi_violations_ratio:.3f}"
            f"\niso dist {r.isolation_distance:.0f}" + (f"\nheld {r.held:.2f}, back {r.back:.2f}" if run == "t45s45" else ""))


def figure(rows, ref, name, title):
    n = len(rows)
    fig, ax = plt.subplots(n, 4, figsize=(15, 2.3 * n), gridspec_kw=dict(width_ratios=[1.1, 2.4, 1.2, 3]), squeeze=False)
    data = [unit(r, u) for r, u in rows]
    refd = unit(*ref) if ref else None
    lim = max(np.abs(d["tpl"]).max() for d in data + ([refd] if refd else []))
    alla = np.concatenate([d["a"] for d in data if d["a"].size])
    alo, ahi = min(0, np.percentile(alla, 0.5)), np.percentile(alla, 99.5)
    for j, ((run, uid), d) in enumerate(zip(rows, data)):
        col = "#444444" if run == "main" else plt.cm.tab10(j % 10)
        extra = (f"cosine to {ref[0]} {ref[1]}: {cos(d['tpl'], refd['tpl']):.2f}\n" if refd is not None and (run, uid) != ref else "")
        ax[j, 0].text(0, 0.5, row_label(run, uid, extra), va="center", fontsize=9, transform=ax[j, 0].transAxes)
        ax[j, 0].axis("off")
        ns = d["tpl"].shape[0]
        for c in range(d["tpl"].shape[1]):
            x = np.arange(ns) + c * (ns + 10)
            if refd is not None and (run, uid) != ref:
                ax[j, 1].plot(x, refd["tpl"][:, c], color="#bbbbbb", lw=2.5)
            ax[j, 1].plot(x, d["tpl"][:, c], color=col, lw=1.3)
        ax[j, 1].set_ylim(-lim * 1.05, lim * 0.6)
        ax[j, 1].set_xticks([]); ax[j, 1].set_ylabel("uV", fontsize=8)
        b = d["bins"]
        ax[j, 2].bar(b[:-1] if b.size == d["acg"].size + 1 else b, d["acg"], width=1.0, color=col)
        ax[j, 2].set_xlim(-50, 50); ax[j, 2].tick_params(labelsize=7)
        ax[j, 3].plot(d["t"], d["a"], ".", ms=1, color=col, alpha=0.4, rasterized=True)
        ax[j, 3].set_xlim(0, 48); ax[j, 3].tick_params(labelsize=7)
        ax[j, 3].set_ylim(alo * 1.1, max(0, ahi) * 1.1)
    ax[-1, 2].set_xlabel("lag (ms)", fontsize=8); ax[-1, 3].set_xlabel("hours", fontsize=8)
    ax[0, 1].set_title("template, 4 channels" + (f"  (grey: {ref[0]} {ref[1]})" if ref else ""), fontsize=9, loc="left")
    ax[0, 2].set_title("autocorrelogram", fontsize=9); ax[0, 3].set_title("spike amplitude (uV) over 48 h", fontsize=9)
    fig.suptitle(title, x=0.01, ha="left", fontsize=11)
    fig.tight_layout()
    fig.savefig(f"{OUT}/{name}.png", dpi=90)
    plt.close(fig)


groups = []
for _, r in T[T.cls == "new"].iterrows():
    d = runs["main"]
    tt = r.tetrode
    cand = [u for u in M.index if M.loc[u, "tetrode"] == tt]
    me = unit("t45s45", r.unit)["tpl"]
    best = max(cand, key=lambda u: cos(me, unit("main", u)["tpl"])) if cand else None
    rows = [("t45s45", int(r.unit))] + ([("main", int(best))] if best is not None else [])
    groups.append(dict(kind="new", tetrode=tt, rows=rows, ref=("main", int(best)) if best is not None else None))
parts = T[T.cls == "part"]
for mu, g in parts.groupby("best_unit"):
    mu = int(mu)
    rows = [("main", mu)] + [("t45s45", int(u)) for u in g.sort_values("spikes", ascending=False).unit]
    groups.append(dict(kind="split", tetrode=M.loc[mu, "tetrode"], rows=rows, ref=("main", mu), n=len(g)))
meta = []
for k, g in enumerate(groups):
    name = f"{g['kind']}_{g['tetrode']}_{k}"
    if g["kind"] == "new":
        title = f"{g['tetrode']}: t45s45 unit {g['rows'][0][1]}, new; below it main's unit on the tetrode with the closest template"
    else:
        title = f"{g['tetrode']}: main unit {g['rows'][0][1]} and the t45s45 units that each hold 0.5 or more of its spikes"
    figure(g["rows"], g["ref"], name, title)
    meta.append(dict(name=name, kind=g["kind"], tetrode=g["tetrode"], rows=g["rows"], title=title))
    print(name, flush=True)
json.dump(meta, open(f"{OUT}/meta.json", "w"), indent=1, default=int)
