"""One spike or two, for the t45s45 re-seed units and the TTM-003-48H units they resemble.

For each event, in the unwhitened traces of the carry's binary, the residual energy left by three models, each
least-squares scaled and searched over time:
  single: the better of the two templates alone, anywhere within 1.5 ms of the event (for pair events, of the
          first unit's spike);
  blend:  both templates at their best alignment (lag within 0.2 ms of it), one spike whose shape can lie
          between the two or scale differently on each channel;
  two:    both templates within 1.5 ms of the event and 0.5 to 1.5 ms apart, with amplitudes over 0, two spikes
          (where the least-squares amplitudes are not both positive, the better template alone at that placement).
second = (blend - two) / the smaller template's energy: how much of a whole spike the two-spike model finds
beyond the blend. The two-spike model's amplitudes are reported with it.
Event types, between an hour before and 1.5 h after the start of the window whose accepted spikes gave the templates:
  pair:    the two units fitted 0.5 to 1.5 ms apart;
  iso_X:   X's spikes with no spike of any unit on the tetrode within 5 ms, and none of X's within 20 ms before;
  burst_X: X's spikes 3 to 10 ms after another of X's, with none of the other unit's within 5 ms, the spikes where
           waveform adaptation would show; under one neuron, pair events are spikes like these fitted twice;
  synth:   an iso_A event with the 3 ms around a real iso_B spike added 0.5 to 1.5 ms away, two spikes for certain.
share_two: the weight on synth in the mixture of synth and the pooled burst events whose distribution of second
best matches the pair events' (least squares between distribution functions).
Writes results_reseed_one_or_two_blend.csv and example traces to the scratchpad. Optional arguments RUN_DIR PAIRS_JSON
TPL_DIR OUT_DIR CSV run it on another carry (PAIRS_JSON: [[A, B, group, window], ...]; templates from
reseed_template_cosines.py run with the same RUN_DIR)."""
import ast, csv, json, sys
import numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import spikeinterface as si
from numpy.lib.stride_tricks import sliding_window_view
from ttm import capture as cp
from ttm import carry as cr

OUT = "/tmp/claude-295375638/-Users-gfindlay-ad-wisc-edu-projects-ttm-ws/e980bd61-79fb-4043-a37f-61959b628a69/scratchpad"
TPL = OUT  # dup_tpl_w{w}.npz from reseed_template_cosines.py
R = "/nvme/neuropixels/tetrode_data/2026-10-20_09-02-12/sortings_carry/t45s45"
PAIRS = [(28, 2016, 7, 25), (15, 2041, 4, 73), (13, 2041, 4, 73),
         (26, 2015, 7, 61), (27, 2015, 7, 61), (26, 2029, 7, 61), (27, 2029, 7, 61)]
N = 400
CSV = "investigations/pipeline-reevaluation/results_reseed_one_or_two_blend.csv"
if len(sys.argv) > 1:
    R, PAIRS, TPL, OUT, CSV = sys.argv[1], [tuple(p) for p in json.loads(sys.argv[2])], *sys.argv[3:6]
s = si.load(f"{R}/sorting"); fs = s.sampling_frequency; ms = fs / 1000
grp = dict(zip(s.unit_ids, s.get_property("group")))
cpj = json.load(open(f"{R}/carry_params.json")); inp = cpj["inputs"]
P = cr.CarryParams(**{k: v for k, v in cpj["params"].items() if k in cr.CarryParams.__dataclass_fields__})
drop = ast.literal_eval(inp["dropped_channels"]) if inp.get("dropped_channels") else []
plain, _ = cr._open(inp["binary"], np.load(inp["whitening"])["W"], drop)
nb, na = P.nbefore, P.nafter; L = nb + na
H = int(round(1.5 * ms)); E = int(round(0.2 * ms)); D0 = int(round(0.5 * ms))
PRE = 2 * H + nb + 5; NW = 4 * H + L + 10
rng = np.random.default_rng(0)


def near(t, y, d):
    j = np.searchsorted(y, t)
    return (np.abs(y[np.clip(j, 0, y.size - 1)] - t) <= d) | (np.abs(y[np.clip(j - 1, 0, y.size - 1)] - t) <= d)


def lagdot(TA, TB, d):  # <TA at 0, TB at d>
    return float((TA[d:] * TB[:L - d]).sum()) if d >= 0 else float((TA[:L + d] * TB[-d:]).sum())


def load(g, c):
    x = cp.load_tetrode_traces(plain, g, c - PRE, c - PRE + NW).astype(np.float64)
    return x - np.median(x, 0)


def auc(a, b):
    return float(np.mean(a[:, None] > b[None, :]) + 0.5 * np.mean(a[:, None] == b[None, :]))


def share_two(p, two, one):
    grid = np.quantile(np.concatenate([p, two, one]), np.linspace(0.01, 0.99, 99))
    F = lambda v: np.mean(v[:, None] <= grid[None, :], 0)
    fp, f2, f1 = F(p), F(two), F(one)
    pis = np.linspace(0, 1, 101)
    return float(pis[np.argmin([((fp - (q * f2 + (1 - q) * f1)) ** 2).sum() for q in pis])])


rows, examples, cdfs = [], {}, {}
for A, B, g, w in PAIRS:
    z = np.load(f"{TPL}/dup_tpl_w{w}.npz")
    TA, TB = z[f"plain_{A}"].astype(np.float64), z[f"plain_{B}"].astype(np.float64)
    nA, nB = (TA ** 2).sum(), (TB ** 2).sum()
    lags = np.arange(-2 * H, 2 * H + 1)
    k = np.array([lagdot(TA, TB, int(d)) for d in lags])
    near0 = np.abs(lags) <= P.max_shift_samples
    sstar = int(lags[near0][np.argmax(k[near0])])
    sets = {}
    for name, ds in (("blend", lags[np.abs(lags - sstar) <= E]),
                     ("two", lags[(np.abs(lags) >= D0) & (np.abs(lags) <= H) & (np.abs(lags - sstar) > E)])):
        sets[name] = (ds, k[np.searchsorted(lags, ds)])

    def models(x):
        xx = (x ** 2).sum()
        win = sliding_window_view(x, (L, x.shape[1]))[:, 0]
        cA = np.einsum("jlc,lc->j", win, TA); cB = np.einsum("jlc,lc->j", win, TB)
        iA = (PRE - H - nb) + np.arange(2 * H + 1)
        out = {"single": xx - max((cA[iA] ** 2).max() / nA, (cB[iA] ** 2).max() / nB)}
        for name, (ds, kk) in sets.items():
            b1 = cA[iA][:, None]; b2 = cB[iA[:, None] + ds[None, :]]
            det = nA * nB - kk[None, :] ** 2
            ex = (nB * b1 ** 2 - 2 * kk[None, :] * b1 * b2 + nA * b2 ** 2) / det
            if name == "two":
                pos = ((nB * b1 - kk[None, :] * b2) > 0) & ((nA * b2 - kk[None, :] * b1) > 0)
                ex = np.where(pos, ex, np.maximum(b1 ** 2 / nA, b2 ** 2 / nB))
                iB = iA[:, None] + ds[None, :]
                ex = np.where((iB >= iA[0]) & (iB <= iA[-1]), ex, -np.inf)
            m = np.unravel_index(np.argmax(ex), ex.shape)
            out[name] = xx - ex[m]
            if name == "two":
                b1m, b2m, km, dm = b1[m[0], 0], b2[m], kk[m[1]], det[0, m[1]]
                if pos[m]:
                    aA, aB = (nB * b1m - km * b2m) / dm, (nA * b2m - km * b1m) / dm
                elif b1m ** 2 / nA >= b2m ** 2 / nB:
                    aA, aB = b1m / nA, 0.0
                else:
                    aA, aB = 0.0, b2m / nB
                out.update(posA=iA[m[0]] + nb, posB=iA[m[0]] + nb + int(ds[m[1]]), aA=aA, aB=aB)
        return out

    lo, hi = int((w / 2 - 1) * 3600 * fs), int((w / 2 + 1.5) * 3600 * fs)
    tr = {u: s.get_unit_spike_train(u) for u in s.unit_ids if grp[u] == grp[A]}
    tr = {u: t[(t >= lo) & (t < hi)] for u, t in tr.items()}
    ta, tb = tr[A], tr[B]
    others = np.sort(np.concatenate(list(tr.values())))
    j = np.searchsorted(tb, ta); pr = []
    for i, t in enumerate(ta):
        for q in (j[i] - 1, j[i]):
            if 0 <= q < tb.size and D0 <= abs(int(tb[q]) - int(t)) <= H:
                pr.append(int(t))
    ev = {"pair": np.array(pr, dtype=np.int64)}
    for X, tx, ty in ((A, ta, tb), (B, tb, ta)):
        cnt = np.searchsorted(others, tx + 5 * ms, side="right") - np.searchsorted(others, tx - 5 * ms, side="left")
        gap = np.full(tx.size, np.inf); gap[1:] = np.diff(tx)
        ev[f"iso_{X}"] = tx[(cnt == 1) & (gap > 20 * ms)]
        ev[f"burst_{X}"] = tx[(gap >= 3 * ms) & (gap <= 10 * ms) & ~near(tx, ty, 5 * ms)]
    ev = {kd: (np.sort(rng.choice(t, min(N, t.size), replace=False)) if t.size else t) for kd, t in ev.items()}
    res = {}
    for kind, t in ev.items():
        res[kind] = []
        for c in t:
            x = load(g, int(c)); res[kind].append(models(x))
            if kind == "pair":
                examples.setdefault((A, B, kind), []).append((x, res[kind][-1], TA, TB))
    res["synth"] = []
    nsyn = min(ev[f"iso_{A}"].size, ev[f"iso_{B}"].size)
    for ca, cb in zip(ev[f"iso_{A}"][:nsyn], rng.permutation(ev[f"iso_{B}"])[:nsyn]):
        x = load(g, int(ca)); xb = load(g, int(cb))[PRE - nb:PRE + na]
        d = int(rng.choice([-1, 1]) * rng.integers(D0, H + 1))
        x[PRE - nb + d:PRE + na + d] += xb
        res["synth"].append(models(x)); examples.setdefault((A, B, "synth"), []).append((x, res["synth"][-1], TA, TB))
    stat = {}
    for kind, rs in res.items():
        if not rs:
            rows.append(dict(A=A, B=B, tetrode=f"TT{g + 1}", window=w, kind=kind, n=0)); continue
        f = lambda key: np.array([r[key] for r in rs])
        second = (f("blend") - f("two")) / min(nA, nB); stat[kind] = second
        rows.append(dict(A=A, B=B, tetrode=f"TT{g + 1}", window=w, align_lag=sstar, kind=kind, n=len(rs),
                         second_median=np.median(second), second_q25=np.percentile(second, 25),
                         second_q75=np.percentile(second, 75), amp_A_median=np.median(f("aA")),
                         amp_B_median=np.median(f("aB")),
                         blend_over_single_median=np.median((f("single") - f("blend")) / f("single"))))
    burst = np.concatenate([stat[kd] for kd in (f"burst_{A}", f"burst_{B}") if kd in stat])
    cdfs[(A, B, g)] = {"pair": stat.get("pair"), "burst": burst, "synth": stat.get("synth"),
                       "isolated": np.concatenate([stat[kd] for kd in (f"iso_{A}", f"iso_{B}") if kd in stat])}
    p = stat.get("pair", np.zeros(0))
    head = (f"{A} vs {B} (TT{g + 1}, window {w}, hours {w / 2 - 1:.1f} to {w / 2 + 1.5:.1f}, {ta.size} and {tb.size} "
            f"spikes, alignment lag {sstar})")
    if p.size >= 50 and burst.size >= 50 and stat.get("synth", np.zeros(0)).size >= 50:
        sh = share_two(p, stat["synth"], burst)
        rows[-6].update(auc_vs_burst=auc(p, burst), auc_vs_synth=auc(p, stat["synth"]), share_two=sh)
        head += (f": pair events against pooled burst events AUC {auc(p, burst):.3f}, against synth "
                 f"{auc(p, stat['synth']):.3f}; share_two {sh:.2f}")
    else:
        head += ": too few events for the comparison"
    print(head)
    for r in rows[-6:]:
        if r["n"]:
            print(f"  {r['kind']:>11} n={r['n']:3d} second median {r['second_median']:.3f} ({r['second_q25']:.3f}-"
                  f"{r['second_q75']:.3f}); two-spike amplitudes {r['amp_A_median']:.2f}, {r['amp_B_median']:.2f}; "
                  f"blend over single {r['blend_over_single_median']:.3f}")

keys = ["A", "B", "tetrode", "window", "align_lag", "kind", "n", "second_median", "second_q25", "second_q75",
        "amp_A_median", "amp_B_median", "blend_over_single_median", "auc_vs_burst", "auc_vs_synth", "share_two"]
with open(CSV, "w", newline="") as fh:
    wr = csv.DictWriter(fh, keys, extrasaction="ignore"); wr.writeheader()
    for r in rows:
        wr.writerow({kk: (round(float(v), 4) if isinstance(v, (float, np.floating)) else v) for kk, v in r.items()})

for (A, B, kind), exs in examples.items():
    gs = np.array([(e[1]["blend"] - e[1]["two"]) for e in exs]); order = np.argsort(gs)
    fig, ax = plt.subplots(2, 4, figsize=(16, 6))
    for a_, q in zip(ax.ravel(), order[np.linspace(0, len(order) - 1, 8).astype(int)]):
        x, m, TA, TB = exs[q]; off = np.arange(x.shape[1]) * np.abs(x).max() * 0.9; tt = np.arange(x.shape[0]) / ms
        fit2 = np.zeros_like(x)
        fit2[m["posA"] - nb:m["posA"] + na] += m["aA"] * TA; fit2[m["posB"] - nb:m["posB"] + na] += m["aB"] * TB
        a_.plot(tt, x - off, color="k", lw=0.8); a_.plot(tt, fit2 - off, color="tab:red", lw=0.9)
        a_.axvline(m["posA"] / ms, color="tab:blue", lw=0.8); a_.axvline(m["posB"] / ms, color="tab:orange", lw=0.8)
        a_.set_title(f"amplitudes {m['aA']:.2f}, {m['aB']:.2f}", fontsize=9); a_.set_yticks([])
    fig.suptitle(f"{kind}: {A} (blue, two-spike fit time) and {B} (orange); red, the two-spike fit; 8 events from "
                 f"least to most second-spike energy", x=0.01, ha="left")
    fig.tight_layout(); fig.savefig(f"{OUT}/blend_{A}_{B}_{kind}.png", dpi=70); plt.close(fig)

fig, ax = plt.subplots(1, len(cdfs), figsize=(3.2 * len(cdfs), 3.2), sharey=True, squeeze=False)
ax = ax[0]
colors = {"pair": "k", "synth": "tab:red", "burst": "tab:blue", "isolated": "tab:gray"}
for a_, ((A, B, g), d) in zip(ax, cdfs.items()):
    for name, v in d.items():
        if v is not None and v.size:
            v = np.sort(v); a_.plot(v, np.arange(1, v.size + 1) / v.size, color=colors[name], lw=1.2, label=f"{name} ({v.size})")
    a_.set_xlim(-0.2, 2.5); a_.set_title(f"TT{g + 1}: {A} and {B}", fontsize=10); a_.set_xlabel("second spike's energy")
    a_.legend(fontsize=7, loc="lower right", frameon=False)
ax[0].set_ylabel("share of events")
fig.tight_layout(); fig.savefig(f"{OUT}/blend_cdfs.png", dpi=80); plt.close(fig)
