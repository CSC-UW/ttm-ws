"""Re-seed duplicates on t45s45: cosines between unit templates built from the same window's accepted spikes,
in whitened and in plain (unwhitened) traces, and against the saved bank templates.
Optional arguments RUN_DIR CASES_JSON OUT_DIR run it on another carry (CASES_JSON: [[window, group, [added units],
[units they may resemble]], ...]); without them, t45s45's cases, written to the scratchpad."""
import ast, json, sys
import numpy as np
from ttm import capture as cp
from ttm import carry as cr
from ttm.tracking import cosine_from_templates

R = "/nvme/neuropixels/tetrode_data/2026-10-20_09-02-12/sortings_carry/t45s45"
if len(sys.argv) > 1:
    R = sys.argv[1]
cpj = json.load(open(f"{R}/carry_params.json")); inp = cpj["inputs"]
P = cr.CarryParams(**{k: v for k, v in cpj["params"].items() if k in cr.CarryParams.__dataclass_fields__})
drop = ast.literal_eval(inp["dropped_channels"]) if inp.get("dropped_channels") else []
plain, white = cr._open(inp["binary"], np.load(inp["whitening"])["W"], drop)
fs = plain.get_sampling_frequency(); wf = int(P.window_s * fs)
CASES = [(25, 7, [2015, 2016], [26, 27, 28]), (61, 7, [2029], [26, 27, 28, 2015, 2016]), (73, 4, [2041], [13, 14, 15, 16, 17, 2014, 2040])]
OUT = "/tmp/claude-295375638/-Users-gfindlay-ad-wisc-edu-projects-ttm-ws/e980bd61-79fb-4043-a37f-61959b628a69/scratchpad"
if len(sys.argv) > 1:
    R, CASES, OUT = sys.argv[1], json.loads(sys.argv[2]), sys.argv[3]
sh = P.max_shift_samples
for w, g, D, E in CASES:
    a, b = w * wf, (w + 1) * wf
    z = np.load(f"{R}/carry/spikes_w{w:02d}.npz")
    acc = z["reason"] == 0
    xs = {"plain": cp.load_tetrode_traces(plain, g, a, b), "white": cp.load_tetrode_traces(white, g, a, b)}
    rng = np.random.default_rng(0)
    tpl = {k: {} for k in xs}
    n = {}
    for u in D + E:
        f = z["frame"][acc & (z["unit"] == u)] - a
        f = f[(f >= P.nbefore) & (f < b - a - P.nafter)]
        n[u] = f.size
        f = rng.choice(f, min(3000, f.size), replace=False) if f.size else f
        for k, x in xs.items():
            tpl[k][u] = np.mean([x[s - P.nbefore: s + P.nafter] for s in f], axis=0) if f.size else None
    bk = np.load(f"{R}/carry/bankin_w{w:02d}.npz")
    bT = {int(i): t for i, t, gg in zip(bk["ids"], bk["T"], bk["group"]) if gg == g}
    print(f"window {w} (hours {w/2:.1f}-{(w+1)/2:.1f}), TT{g+1}; accepted spikes:", n)
    for d in D:
        for e in E:
            if tpl["plain"][d] is None or tpl["plain"][e] is None:
                continue
            c = {k: cosine_from_templates(tpl[k][d], tpl[k][e], max_shift_samples=sh) for k in xs}
            cb = cosine_from_templates(bT[d][:, :tpl["white"][d].shape[1]], bT[e][:, :tpl["white"][d].shape[1]], max_shift_samples=sh)
            print(f"  {d} vs {e}: data plain {c['plain']:.3f}, data whitened {c['white']:.3f}, bank whitened {cb:.3f}")
    for u in D + E:
        if tpl["white"][u] is not None:
            nc = tpl["white"][u].shape[1]
            print(f"  {u}: data vs bank template (whitened) {cosine_from_templates(tpl['white'][u], bT[u][:, :nc], max_shift_samples=sh):.3f}; "
                  f"peak |plain| {np.abs(tpl['plain'][u]).max():.1f}, peak |white| {np.abs(tpl['white'][u]).max():.2f}")
    np.savez(f"{OUT}/dup_tpl_w{w}.npz",
             **{f"{k}_{u}": v for k in tpl for u, v in tpl[k].items() if v is not None},
             **{f"bank_{u}": bT[u] for u in D + E if u in bT})
