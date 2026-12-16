"""Re-seeds of a run rebuilt from its own re-seed sorts (MountainSort5 is not rerun), with 500 random spikes per
cluster (the run's rule, so the units added must be the run's) and with every spike, against the bank as it stood
before each re-seed (bank_wNN.npz less the units that re-seed added, from the run's log). Bad periods are read as
the run read them (seed_cut_bad_periods off), so only the templates differ. args: run_dir drop windows (12,24,...)"""
import sys, ast, re, json, time, pathlib, dataclasses, numpy as np
from ttm import carry as cr
from ttm.tracking import cosine_from_templates
run, drop, windows = pathlib.Path(sys.argv[1]), sys.argv[2].split(","), [int(w) for w in sys.argv[3].split(",")]
info = json.loads((run / "carry_params.json").read_text())["inputs"]
W = np.load(run / "whitening.npz")["W"]
plain, white = cr._open(run / "binary", W, drop)
fs = plain.get_sampling_frequency()
bad = cr.read_bad_periods(info["bad_periods"], fs)
win = int(cr.CarryParams().window_s * fs)
log = (run / "ttm-sort.log").read_text()
for w in windows:
    added_run = ast.literal_eval(re.search(rf"reseed after window {w}: \+\d+ units (\[.*\])", log)[1])
    full = cr.Bank.load(run / "carry" / f"bank_w{w:02d}.npz")
    keep = ~np.isin(full.ids, [u for u, _, _ in added_run])
    before = cr.Bank(full.ids[keep], full.group[keep], full.T[keep])
    a, b = w * win, min((w + 1) * win, plain.get_num_frames())
    out = {}
    for ms in (500, None):
        params = dataclasses.replace(cr.CarryParams(), seed_cut_bad_periods=False, template_max_spikes=ms)
        t0 = time.time()
        nb = cr.reseed(plain, white, before, a, b, run / "reseed_sorts" / f"reseed_w{w}", params, n_jobs=16, bad_periods=bad)
        new = ~np.isin(nb.ids, before.ids)
        out[ms] = (nb.group[new], nb.T[new], time.time() - t0)
    g5, T5, t5 = out[500]
    ga, Ta, ta = out[None]
    same_as_run = sorted(g5.tolist()) == sorted(g for _, g, _ in added_run) and np.allclose(T5, full.T[~keep])
    pairs, used, hit = [], set(), set()
    for i in range(len(ga)):
        cs = [(cosine_from_templates(Ta[i], T5[j], max_shift_samples=10), j) for j in range(len(g5)) if g5[j] == ga[i] and j not in used]
        c, j = max(cs, default=(np.nan, None))
        if j is not None and c >= 0.9:
            used.add(j); hit.add(i); pairs.append(c)
    only5 = sorted(int(g5[j]) + 1 for j in range(len(g5)) if j not in used)
    onlya = sorted(int(ga[i]) + 1 for i in range(len(ga)) if i not in hit)
    print(f"w{w}: run +{len(added_run)}, 500 replay +{len(g5)} (the run's: {same_as_run}, {t5:.0f} s), every spike +{len(ga)} "
          f"({ta:.0f} s); matched {len(pairs)} (shift-cosine {min(pairs, default=np.nan):.3f} to {max(pairs, default=np.nan):.3f}); "
          f"only with 500: TT{only5}; only with every spike: TT{onlya}", flush=True)
