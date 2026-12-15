"""Re-seed B (masked) with another noise seed; additions compared with B seed 0, A and C by shift-cosine.
args: run_dir window_binary window_index cmp_dir noise_seed"""
import sys, json, pathlib, numpy as np, pandas as pd
from ttm import carry as cr
from ttm.bad_periods import MaskedPeriodsRecording
from ttm.tracking import cosine_from_templates, sort_chunk, to_int_numpy_sorting
run, wbin, w, cmp, seed = pathlib.Path(sys.argv[1]), sys.argv[2], int(sys.argv[3]), pathlib.Path(sys.argv[4]), int(sys.argv[5])
params = cr.CarryParams()
info = json.loads((run / "carry_params.json").read_text())["inputs"]
plain = cr.open_sorting_recording(wbin); fs = plain.get_sampling_frequency()
W = np.load(run / "whitening.npz")["W"]
win = int(params.window_s * fs)
if plain.get_num_frames() > win:
    a, b = w * win, min((w + 1) * win, plain.get_num_frames()); plain = plain.frame_slice(a, b); plain.reset_times()
else:
    a, b = w * win, w * win + plain.get_num_frames()
white = cr.whitened_recording(plain, W)
groups = np.asarray(plain.get_property("group")).astype(int)
wbad = cr.window_bad_periods(cr.read_bad_periods(info["bad_periods"], fs), a, b)
noise_p = cr.channel_noise(plain, wbad, chunk_s=0.5)
periods = [(s, e, np.flatnonzero(groups == g).tolist()) for g, iv in wbad.items() for s, e in iv]
masked = MaskedPeriodsRecording(plain, periods, mode="noise", noise_levels=noise_p, seed=seed)
chans = [c for c, g in zip(masked.channel_ids, groups) if g in wbad]
S = to_int_numpy_sorting(sort_chunk(masked.select_channels(chans), cmp / f"B_seed{seed}", whitening_seed=params.whitening_seed,
                                    detect_threshold=params.detect_threshold))
noise_w = cr.channel_noise(white, wbad, chunk_s=params.seed_noise_chunk_s)
nsp = np.array([len(S.get_unit_spike_train(u)) for u in S.unit_ids])
S = S.select_units(S.unit_ids[nsp > 0])
dense, snr = cr.unit_templates(S, white, n_jobs=16, with_snr=True, seed=params.template_seed, noise=noise_w)
sg = np.asarray(S.get_property("group")).astype(int)
bankA = cr.Bank.load(run / "carry" / f"bank_w{w:02d}.npz")
import ast, re
added = ast.literal_eval(re.search(rf"reseed after window {w}: \+\d+ units (\[.*\])", (run / "ttm-sort.log").read_text())[1])
pre = ~np.isin(bankA.ids, [u for u, _, _ in added])
outb = cr.Bank(bankA.ids[pre], bankA.group[pre], bankA.T[pre])
ref = {t: np.load(cmp / f"added_{t}.npz") for t in "ABC"}
ref["A"] = {"ids": bankA.ids[~pre], "group": bankA.group[~pre], "T": bankA.T[~pre]}
nid = 5000; rows = []
print("per group: clusters, spikes:", {int(g): (int((sg == g).sum()), int(nsp[nsp > 0][sg == g].sum())) for g in sorted(wbad)})
for j, u in enumerate(S.unit_ids):
    g = sg[j]; n = len(S.get_unit_spike_train(u))
    if snr[j] < params.seed_min_snr or n < params.seed_min_spikes:
        continue
    t = dense[j][:, groups == g]
    best = max((cosine_from_templates(t, bt[:, :t.shape[1]], max_shift_samples=params.max_shift_samples)
                for bt in outb.T[outb.group == g]), default=-1.0)
    if best >= params.reseed_add_cos:
        continue
    tp = cr._pad(t, outb.T.shape[2])
    outb = cr.Bank(np.r_[outb.ids, nid], np.r_[outb.group, g], np.concatenate([outb.T, tp[None]]))
    near = {}
    for k, r in ref.items():
        m = np.asarray(r["group"]) == g
        cs = [(cosine_from_templates(t, rt[:, :t.shape[1]], max_shift_samples=params.max_shift_samples), int(i))
              for rt, i in zip(np.asarray(r["T"])[m], np.asarray(r["ids"])[m])]
        near[k] = max(cs, default=(np.nan, -1))
    rows.append(dict(id=nid, group=int(g), n=n, snr=round(float(snr[j]), 2), bank_cos=round(float(best), 3),
                     **{f"{k}": f"{v[1]} ({v[0]:.3f})" for k, v in near.items()}))
    nid += 1
print(pd.DataFrame(rows).to_string(index=False))
