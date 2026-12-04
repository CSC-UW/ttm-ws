"""One neuron or two: t45s45 28 and 2016 on TT8 (TTM-003-48H), tests that waveform adaptation cannot fake.
1. Burst order: share of 2016's spikes with a 28 spike 2-15 ms before, and after, against chance.
2. State: correlation of 10 s binned rates over the hours both are matched; channel peak ratios of their templates.
3. Near-coincident events (28 and 2016 within 0.5-1.5 ms): residual energy of the plain trace with one template
   (the better of the two, each least-squares scaled at its fitted time) and with both; the same for control events
   where a 28 spike has no 2016 spike within 5 ms, with 2016's template placed 0.5-1.5 ms away at random.
Writes example traces to adapt_examples.png."""
import ast, json
import numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import spikeinterface as si
from ttm import capture as cp
from ttm import carry as cr

OUT = "/tmp/claude-295375638/-Users-gfindlay-ad-wisc-edu-projects-ttm-ws/e980bd61-79fb-4043-a37f-61959b628a69/scratchpad"
R = "/nvme/neuropixels/tetrode_data/2026-10-20_09-02-12/sortings_carry/t45s45"
A, B, g = 28, 2016, 7
s = si.load(f"{R}/sorting"); fs = s.sampling_frequency
ta, tb = s.get_unit_spike_train(A), s.get_unit_spike_train(B)
lo, hi = max(ta[0], tb[0]), min(ta[-1], tb[-1])
ta, tb = ta[(ta >= lo) & (ta < hi)], tb[(tb >= lo) & (tb < hi)]
ms = fs / 1000
# 1. burst order
def share_with(x, y, d0, d1):  # share of x with a y spike in (x - d1, x - d0]
    j1 = np.searchsorted(y, x - d0 * ms, side="right"); j0 = np.searchsorted(y, x - d1 * ms, side="left")
    return float(np.mean(j1 > j0))
ra, rb = ta.size / ((hi - lo) / fs), tb.size / ((hi - lo) / fs)
chance_a = 1 - np.exp(-ra * 13e-3)
print(f"rates over {(hi-lo)/fs/3600:.1f} h: {A} {ra:.1f} Hz, {B} {rb:.1f} Hz")
print(f"share of {B}'s spikes with a {A} spike 2-15 ms before: {share_with(tb, ta, 2, 15):.3f}; after: {share_with(tb, ta, -15, -2):.3f}; chance {chance_a:.3f}")
# 2. state
bins = np.arange(lo, hi, int(10 * fs))
ca, _ = np.histogram(ta, bins); cb, _ = np.histogram(tb, bins)
print(f"10 s rate correlation {np.corrcoef(ca, cb)[0,1]:.3f}; bins where only one fires: {A} only {np.mean((ca>0)&(cb==0)):.3f}, {B} only {np.mean((cb>0)&(ca==0)):.3f}")
z = np.load(f"{OUT}/dup_tpl_w25.npz")
TA, TB = z[f"plain_{A}"], z[f"plain_{B}"]
pa, pb = np.abs(TA).max(0), np.abs(TB).max(0)
print(f"channel peak amplitudes (plain, uV-scale units): {A} {np.round(pa,1)}, {B} {np.round(pb,1)}; ratio {np.round(pb/pa,2)}")
# 3. near-coincident events
cpj = json.load(open(f"{R}/carry_params.json")); inp = cpj["inputs"]
P = cr.CarryParams(**{k: v for k, v in cpj["params"].items() if k in cr.CarryParams.__dataclass_fields__})
drop = ast.literal_eval(inp["dropped_channels"]) if inp.get("dropped_channels") else []
plain, _ = cr._open(inp["binary"], np.load(inp["whitening"])["W"], drop)
nb, na = P.nbefore, P.nafter
j = np.searchsorted(tb, ta)
pairs = []
for i, t in enumerate(ta):
    for k in (j[i] - 1, j[i]):
        if 0 <= k < tb.size and 0.5 * ms <= abs(int(tb[k]) - int(t)) <= 1.5 * ms:
            pairs.append((int(t), int(tb[k])))
rng = np.random.default_rng(0)
pairs = [pairs[i] for i in rng.choice(len(pairs), min(400, len(pairs)), replace=False)]
iso = ta[(np.abs(tb[np.clip(j, 0, tb.size - 1)] - ta) > 5 * ms) & (np.abs(tb[np.clip(j - 1, 0, tb.size - 1)] - ta) > 5 * ms)]
iso = rng.choice(iso, 400, replace=False)
ctrl = [(int(t), int(t + rng.choice([-1, 1]) * rng.uniform(0.5, 1.5) * ms)) for t in iso]
def place(T, n, at):
    out = np.zeros((n, T.shape[1])); s0 = at - nb
    a0, a1 = max(0, s0), min(n, s0 + T.shape[0]); out[a0:a1] = T[a0 - s0:a1 - s0]; return out
def fit(events):
    gains, ex = [], []
    for t1, t2 in events:
        start = min(t1, t2) - nb - 30; n = (max(t1, t2) - start) + na + 30
        x = cp.load_tetrode_traces(plain, g, start, start + n).astype(np.float64)
        x -= np.median(x, 0)
        XA, XB = place(TA, n, t1 - start), place(TB, n, t2 - start)
        def resid(cols):
            M = np.stack([c.ravel() for c in cols], 1); coef, *_ = np.linalg.lstsq(M, x.ravel(), rcond=None)
            return float(((x.ravel() - M @ coef) ** 2).sum()), coef
        e1 = min(resid([XA])[0], resid([XB])[0]); e2, coef = resid([XA, XB])
        gains.append((e1 - e2) / max(e1, 1e-9)); ex.append((x, XA, XB, coef, t1 - start, t2 - start))
    return np.array(gains), ex
gp, exp_ = fit(pairs); gc, _ = fit(ctrl)
print(f"near-coincident pairs: {len(pairs)}; residual energy removed by the second template: median {np.median(gp):.3f} "
      f"(25-75%: {np.percentile(gp,25):.3f}-{np.percentile(gp,75):.3f}); controls (isolated 28 spike, 2016 placed 0.5-1.5 ms away): "
      f"median {np.median(gc):.3f} ({np.percentile(gc,25):.3f}-{np.percentile(gc,75):.3f}); share of pairs above the controls' 95th percentile "
      f"{np.mean(gp > np.percentile(gc,95)):.3f}")
fig, ax = plt.subplots(3, 4, figsize=(16, 9)); order = np.argsort(gp)
for a_, k in zip(ax.ravel(), order[np.linspace(0, len(order) - 1, 12).astype(int)]):
    x, XA, XB, coef, p1, p2 = exp_[k]; off = np.arange(x.shape[1]) * np.abs(x).max() * 0.9
    tt = np.arange(x.shape[0]) / ms
    a_.plot(tt, x - off, color="k", lw=0.8); a_.plot(tt, coef[0] * XA + coef[1] * XB - off, color="tab:red", lw=1)
    a_.axvline(p1 / ms, color="tab:blue", lw=0.8); a_.axvline(p2 / ms, color="tab:orange", lw=0.8)
    a_.set_title(f"second template removes {gp[k]:.2f}", fontsize=9); a_.set_yticks([])
fig.suptitle(f"TT8: {A} (blue line) and {B} (orange line) fitted 0.5-1.5 ms apart; black trace, red both templates scaled; ordered by gain", x=0.01, ha="left")
fig.tight_layout(); fig.savefig(f"{OUT}/adapt_examples.png", dpi=80)
