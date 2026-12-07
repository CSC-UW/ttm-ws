"""One figure of chosen units from runs of one session: per unit its template on its tetrode's four channels (grey:
the first row's), autocorrelogram and amplitude over the session, with numbers from native_48h.py's units table;
then the cross-correlograms between each pair of the units of the run named by --ccg.
~/projects/ttm-ws/.venv/bin/python native_units_figure.py SORTINGS_DIR UNITS_CSV OUT_PNG RUN:UNIT [RUN:UNIT ...]
    [--ccg RUN] [--title TITLE] [--renamed FOLDER=TABLE_RUN[,...]]
RUN is the run's folder in SORTINGS_DIR; --renamed gives the name the units table has for a folder renamed since."""
import argparse
import itertools

import matplotlib
import numpy as np
import pandas as pd

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import spikeinterface as si


def load(sdir, run):
    a = si.load_sorting_analyzer(f"{sdir}/{run}/analyzer.zarr", load_extensions=False)
    ccg, bins = a.get_extension("correlograms").get_data()
    return dict(ids=[int(u) for u in a.unit_ids], tpl=a.get_extension("templates").get_data(operator="average"),
                ccg=ccg, bins=bins, sv=a.sorting.to_spike_vector(), amp=a.get_extension("spike_amplitudes").get_data(),
                grp=np.asarray(a.rec_attributes["properties"]["group"]).astype(int), fs=a.sampling_frequency,
                ugrp=np.asarray(a.sorting.get_property("group")).astype(int), hours=a.get_total_duration() / 3600)


def unit(d, uid):
    i = d["ids"].index(uid)
    m = d["sv"]["unit_index"] == i
    t, a = d["sv"]["sample_index"][m] / d["fs"] / 3600, d["amp"][m]
    k = np.random.default_rng(0).choice(t.size, min(15000, t.size), replace=False)
    return dict(i=i, tpl=d["tpl"][i][:, d["grp"] == d["ugrp"][i]], acg=d["ccg"][i, i], t=t[k], a=a[k])


def cos(x, y):
    return float((x * y).sum() / np.sqrt((x ** 2).sum() * (y ** 2).sum()))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("sdir"); ap.add_argument("units_csv"); ap.add_argument("out"); ap.add_argument("rows", nargs="+")
    ap.add_argument("--ccg", default=None); ap.add_argument("--title", default="")
    ap.add_argument("--renamed", default="")
    a = ap.parse_args()
    rows = [(r.split(":")[0], int(r.split(":")[1])) for r in a.rows]
    U = pd.read_csv(a.units_csv).set_index(["run", "unit"])
    table_run = dict(x.split("=") for x in a.renamed.split(",") if x)
    runs = {r: load(a.sdir, r) for r in {r for r, _ in rows}}
    data = [unit(runs[r], u) for r, u in rows]
    ref = data[0]["tpl"]
    lim = max(np.abs(d["tpl"]).max() for d in data)
    alla = np.concatenate([d["a"] for d in data])
    alo, ahi = min(0, np.percentile(alla, 0.5)), np.percentile(alla, 99.5)
    hours = max(d["hours"] for d in runs.values())
    pairs = list(itertools.combinations([(r, u) for r, u in rows if r == a.ccg], 2)) if a.ccg else []
    n = len(rows) + (1 if pairs else 0)
    fig, ax = plt.subplots(n, 4, figsize=(15, 2.3 * n), gridspec_kw=dict(width_ratios=[1.2, 2.4, 1.2, 3]), squeeze=False)
    for j, ((run, uid), d) in enumerate(zip(rows, data)):
        col = plt.cm.tab10(j % 10)
        r = U.loc[(table_run.get(run, run), uid)]
        txt = (f"{run} {uid}\n{r.spikes:,} spikes, {r.rate_hz:.1f} Hz\nsnr {r.snr:.1f}, isi viol {r.isi_violations_ratio:.3f}"
               f"\niso dist {r.isolation_distance:.0f}\nother run holds {r.any_held:.2f}" + (f"\ncosine to row 1: {cos(d['tpl'], ref):.2f}" if j else ""))
        ax[j, 0].text(0, 0.5, txt, va="center", fontsize=8.5, transform=ax[j, 0].transAxes); ax[j, 0].axis("off")
        ns = d["tpl"].shape[0]
        for c in range(d["tpl"].shape[1]):
            x = np.arange(ns) + c * (ns + 10)
            if j:
                ax[j, 1].plot(x, ref[:, c], color="#bbbbbb", lw=2.5)
            ax[j, 1].plot(x, d["tpl"][:, c], color=col, lw=1.3)
        ax[j, 1].set_ylim(-lim * 1.05, lim * 0.6); ax[j, 1].set_xticks([]); ax[j, 1].set_ylabel("uV", fontsize=8)
        b = runs[run]["bins"]
        ax[j, 2].bar(b[:-1] if b.size == d["acg"].size + 1 else b, d["acg"], width=1.0, color=col)
        ax[j, 2].set_xlim(-50, 50); ax[j, 2].tick_params(labelsize=7)
        ax[j, 3].plot(d["t"], d["a"], ".", ms=1, color=col, alpha=0.4, rasterized=True)
        ax[j, 3].set_xlim(0, hours); ax[j, 3].set_ylim(alo * 1.1, max(0, ahi) * 1.1); ax[j, 3].tick_params(labelsize=7)
    if pairs:
        k = len(rows)
        ax[k, 0].text(0, 0.5, f"cross-correlograms,\n{a.ccg}", va="center", fontsize=8.5, transform=ax[k, 0].transAxes)
        ax[k, 0].axis("off")
        sub = ax[k, 1:]
        for s in sub:
            s.axis("off")
        gs = sub[0].get_gridspec()
        inner = gs[k, 1:].subgridspec(1, len(pairs))
        b = runs[a.ccg]["bins"]
        for p, ((_, u1), (_, u2)) in enumerate(pairs):
            s = fig.add_subplot(inner[0, p])
            d = runs[a.ccg]
            c = d["ccg"][d["ids"].index(u1), d["ids"].index(u2)]
            s.bar(b[:-1] if b.size == c.size + 1 else b, c, width=1.0, color="#555555")
            s.set_xlim(-50, 50); s.set_title(f"{u1} x {u2}", fontsize=8); s.tick_params(labelsize=6)
    ax[-1, 2].set_xlabel("lag (ms)", fontsize=8); ax[len(rows) - 1, 3].set_xlabel("hours", fontsize=8)
    ax[0, 1].set_title("template, 4 channels (grey: row 1)", fontsize=9, loc="left")
    ax[0, 2].set_title("autocorrelogram", fontsize=9); ax[0, 3].set_title("spike amplitude (uV)", fontsize=9)
    fig.suptitle(a.title, x=0.01, ha="left", fontsize=11)
    fig.tight_layout(); fig.savefig(a.out, dpi=90); plt.close(fig)


if __name__ == "__main__":
    main()
