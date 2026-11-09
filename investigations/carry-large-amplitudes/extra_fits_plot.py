"""Example whitened traces around one unit's fits that run B accepts and run A does not, next to fits
both accept, from extra_fits.py's saved snippets.

Each panel is 6 ms of the tetrode's four whitened wires around a fit of the unit, its frame at 0. Grey is
the trace. Red is run B's fit of the unit (template times its amplitude), and blue run A's fit of the
paired unit within 9 samples, if any (dashed when run A did not accept it). The title gives each run's snr
and peeled cosine as stored.

Arguments: session folder name, run A, run B, scratch folder of extra_fits.py, window, tetrode (from 1),
unit (run B's id; run A's paired unit has the same id here), output PNG, then the number of B-only and
shared examples."""
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

SESSION, RA, RB, SC = sys.argv[1:5]
W, TT, U, OUT = int(sys.argv[5]), int(sys.argv[6]), int(sys.argv[7]), sys.argv[8]
N_ONLY, N_SHARED = int(sys.argv[9]), int(sys.argv[10])
B = f"/nvme/neuropixels/tetrode_data/{SESSION}/sortings_carry"
NB, HALF, SHOW = 30, 150, 90
FS = 30000

ex = np.load(f"{SC}/extra_fits_w{W:02d}_TT{TT}.npz")
sp = {r: np.load(f"{B}/{r}/carry/spikes_w{W:02d}.npz") for r in (RA, RB)}
tmpl = {r: dict(zip(ex[f"ids_{r}"].tolist(), ex[f"T_{r}"])) for r in (RA, RB)}


def fit_at(r, f, u):
    z = sp[r]
    m = (z["unit"] == u) & (np.abs(z["frame"] - f) <= 9)
    if not m.any():
        return None
    k = np.flatnonzero(m)[np.argmin(np.abs(z["frame"][m] - f))]
    return {k2: z[k2][k] for k2 in ("frame", "a", "snr", "cos_pl", "reason")}


panels = [("only", i) for i in range(N_ONLY)] + [("shared", i) for i in range(N_SHARED)]
ncol = 4
nrow = int(np.ceil(len(panels) / ncol))
fig, axes = plt.subplots(nrow, ncol, figsize=(3.2 * ncol, 2.9 * nrow), sharey=True)
t_ms = (np.arange(-SHOW, SHOW) / FS) * 1e3
spread = None
for ax, (kind, i) in zip(axes.flat, panels):
    frames, x = ex[f"{kind}_{U}_frames"], ex[f"{kind}_{U}_x"]
    f, snip = int(frames[i]), x[i][HALF - SHOW:HALF + SHOW]
    if spread is None:
        spread = 1.2 * np.abs(tmpl[RB][U]).max() * 2
    for c in range(snip.shape[1]):
        ax.plot(t_ms, snip[:, c] - c * spread, color="0.55", lw=0.8)
    title = []
    for r, color in ((RB, "#c0392b"), (RA, "#2e6fba")):
        d = fit_at(r, f, U)
        if d is None:
            title.append(f"{r}: no fit")
            continue
        t = tmpl[r][U] * d["a"]
        s = int(d["frame"]) - f
        tt = (np.arange(t.shape[0]) - NB + s) / FS * 1e3
        for c in range(t.shape[1]):
            ax.plot(tt, t[:, c] - c * spread, color=color, lw=1.2, ls="-" if d["reason"] == 0 else "--")
        title.append(f"{r}: snr {d['snr']:.1f}, cos {d['cos_pl']:.2f}{'' if d['reason'] == 0 else ' (rej.)'}")
    ax.set_title(("only " + RB if kind == "only" else "both") + "\n" + "\n".join(title), fontsize=7.5)
    ax.set_xlim(t_ms[0], t_ms[-1])
    ax.set_yticks([])
    ax.tick_params(labelsize=7)
    for side in ("top", "right", "left"):
        ax.spines[side].set_visible(False)
for ax in axes.flat[len(panels):]:
    ax.axis("off")
for ax in axes[-1]:
    ax.set_xlabel("ms from the fit", fontsize=8)
fig.suptitle(f"TTM-003-48H-2, window {W}, TT{TT}, unit {U}: whitened traces (grey), {RB}'s fit (red), "
             f"{RA}'s fit (blue; dashed when not accepted)", fontsize=9)
fig.tight_layout()
fig.savefig(OUT, dpi=130)
print(OUT)
