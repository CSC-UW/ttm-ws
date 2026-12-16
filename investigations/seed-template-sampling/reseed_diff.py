"""Why a re-seed admits a cluster with one template rule and not the other: per cluster of the given tetrodes,
its spikes, its snr and its best shift-cosine to its tetrode's templates (the bank before the re-seed plus the
clusters that rule admitted before it, as ``ttm.carry.reseed`` takes them), with 500 random spikes and with
every spike. args: run_dir drop window:tetrode,tetrode ... (tetrodes 1-based)"""
import sys, ast, re, json, pathlib, dataclasses, numpy as np
from ttm import carry as cr
from ttm.tracking import cosine_from_templates
run, drop = pathlib.Path(sys.argv[1]), sys.argv[2].split(",")
info = json.loads((run / "carry_params.json").read_text())["inputs"]
W = np.load(run / "whitening.npz")["W"]
plain, white = cr._open(run / "binary", W, drop)
fs = plain.get_sampling_frequency()
bad = cr.read_bad_periods(info["bad_periods"], fs)
win = int(cr.CarryParams().window_s * fs)
log = (run / "ttm-sort.log").read_text()
groups = np.asarray(white.get_property("group")).astype(int)
for arg in sys.argv[3:]:
    w, tts = int(arg.split(":")[0]), [int(t) - 1 for t in arg.split(":")[1].split(",")]
    added_run = ast.literal_eval(re.search(rf"reseed after window {w}: \+\d+ units (\[.*\])", log)[1])
    full = cr.Bank.load(run / "carry" / f"bank_w{w:02d}.npz")
    keep = ~np.isin(full.ids, [u for u, _, _ in added_run])
    a, b = w * win, min((w + 1) * win, plain.get_num_frames())
    params = dataclasses.replace(cr.CarryParams(), seed_cut_bad_periods=False)
    win_p, win_w = plain.frame_slice(a, b), white.frame_slice(a, b)
    win_p.reset_times(); win_w.reset_times()
    rs = cr.sort_window(win_p, run / "reseed_sorts" / f"reseed_w{w}", params, bad_periods=cr.window_bad_periods(bad, a, b))
    noise = cr._seed_noise(win_w, params, bad, a, b, 16)
    rgrp = np.asarray(rs.get_property("group")).astype(int)
    res = {}
    for ms in (500, None):
        dense, snr = cr.unit_templates(rs, win_w, n_jobs=16, with_snr=True, seed=params.template_seed, noise=noise, max_spikes=ms)
        T, G, rows = list(full.T[keep]), list(full.group[keep]), []
        for j, cu in enumerate(rs.unit_ids):
            g, n = rgrp[j], len(rs.get_unit_spike_train(cu))
            t = dense[j][:, groups == g]
            best = max((cosine_from_templates(t, bt[:, :t.shape[1]], max_shift_samples=params.max_shift_samples)
                        for bt, bg in zip(T, G) if bg == g), default=-1.0)
            ok = snr[j] >= params.seed_min_snr and n >= params.seed_min_spikes and best < params.reseed_add_cos
            if ok:
                T.append(cr._pad(t, full.T.shape[2])); G.append(g)
            rows.append((cu, g, n, snr[j], best, ok))
        res[ms] = rows
    print(f"w{w}")
    for r5, ra in zip(res[500], res[None]):
        if r5[1] in tts:
            print(f"  TT{r5[1] + 1} cluster {r5[0]}: {r5[2]} spikes; snr {r5[3]:.2f} / {ra[3]:.2f}; best cosine {r5[4]:.3f} / {ra[4]:.3f}; "
                  f"admitted {r5[5]} / {ra[5]}  (500 random / every spike)", flush=True)
