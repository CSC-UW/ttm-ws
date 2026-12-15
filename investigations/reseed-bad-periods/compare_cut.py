"""Re-seed D: MountainSort5 on each tetrode's stretches clear of its bad periods, joined end to end (A's clusters on
tetrodes without bad periods), frames mapped back; selected by the re-seed rule as in compare.py. Writes added_D.npz
and clusters_D.csv into cmp_dir. args: run_dir window_binary window_index cmp_dir"""
import sys, json, ast, re, pathlib, numpy as np, pandas as pd, spikeinterface as si
from ttm import carry as cr
from ttm.tracking import cosine_from_templates
run, wbin, w, cmp = pathlib.Path(sys.argv[1]), sys.argv[2], int(sys.argv[3]), pathlib.Path(sys.argv[4])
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
n = plain.get_num_frames()
wbad = cr.window_bad_periods(cr.read_bad_periods(info["bad_periods"], fs), a, b)
A = cr.sort_window(None, run / "reseed_sorts" / f"reseed_w{w}", params)
ga = np.asarray(A.get_property("group")).astype(int)
trains, tg = {}, {}
for u, g in zip(A.unit_ids, ga):
    if g not in wbad:
        trains[int(u)] = A.get_unit_spike_train(u); tg[int(u)] = int(g)
junctions = {}
for g, iv in sorted(wbad.items()):
    clean, s0 = [], 0
    for s, e in sorted(iv):
        if s > s0: clean.append((s0, s))
        s0 = max(s0, e)
    if s0 < n: clean.append((s0, n))
    chans = [c for c, gg in zip(plain.channel_ids, groups) if gg == g]
    rg = plain.select_channels(chans)
    cat = si.concatenate_recordings([rg.frame_slice(s, e) for s, e in clean])
    lens = np.array([e - s for s, e in clean]); cum = np.r_[0, np.cumsum(lens)]
    starts = np.array([s for s, _ in clean])
    junctions[g] = [(e - 30, e) for _, e in clean[:-1]] + [(s, s + 30) for s, _ in clean[1:]]
    S = cr.sort_window(cat, cmp / "D_cut" / f"g{g}", params)
    for u in S.unit_ids:
        f = S.get_unit_spike_train(u)
        k = np.searchsorted(cum, f, side="right") - 1
        trains[100000 * (g + 1) + int(u)] = starts[k] + (f - cum[k]); tg[100000 * (g + 1) + int(u)] = int(g)
D = si.NumpySorting.from_unit_dict([trains], sampling_frequency=fs)
D.set_property("group", np.array([tg[int(u)] for u in D.unit_ids]))
noise_w = cr.channel_noise(white, wbad, chunk_s=params.seed_noise_chunk_s)
log = (run / "ttm-sort.log").read_text()
added_run = ast.literal_eval(re.search(rf"reseed after window {w}: \+\d+ units (\[.*\])", log)[1])
bank = cr.Bank.load(run / "carry" / f"bank_w{w:02d}.npz")
bank0 = cr.Bank(bank.ids[~np.isin(bank.ids, [u for u, _, _ in added_run])], bank.group[~np.isin(bank.ids, [u for u, _, _ in added_run])],
                bank.T[~np.isin(bank.ids, [u for u, _, _ in added_run])])
nsp = np.array([len(D.get_unit_spike_train(u)) for u in D.unit_ids])
D2 = D.select_units(D.unit_ids[nsp > 0])
dense, snr = cr.unit_templates(D2, white, n_jobs=16, with_snr=True, seed=params.template_seed, noise=noise_w)
rg = np.asarray(D2.get_property("group")).astype(int)
outb = bank0.copy(); nid = max(2000, int(bank0.ids.max()) + 1); rows = []
for j, cu in enumerate(D2.unit_ids):
    st = D2.get_unit_spike_train(cu); g = rg[j]
    inb = np.zeros(st.size, bool)
    for s, e in wbad.get(int(g), []): inb |= (st >= s) & (st < e)
    nj = int(sum(((st >= x0) & (st < x1)).sum() for x0, x1 in junctions.get(int(g), [])))
    row = dict(tag="D", cluster=int(cu), group=int(g), n=int(st.size), frac_bad=float(inb.mean()), near_junction=nj,
               snr=float(snr[j]), added=False, best_cos=np.nan)
    if snr[j] >= params.seed_min_snr and st.size >= params.seed_min_spikes:
        t = dense[j][:, groups == g]
        best = max((cosine_from_templates(t, bt[:, :t.shape[1]], max_shift_samples=params.max_shift_samples)
                    for bt in outb.T[outb.group == g]), default=-1.0)
        row["best_cos"] = float(best)
        if best < params.reseed_add_cos:
            tp = cr._pad(t, outb.T.shape[2])
            outb = cr.Bank(np.r_[outb.ids, nid], np.r_[outb.group, g], np.concatenate([outb.T, tp[None]]))
            row["added"] = True; row["new_id"] = nid; nid += 1
    rows.append(row)
df = pd.DataFrame(rows); df.to_csv(cmp / "clusters_D.csv", index=False)
np.savez(cmp / "added_D.npz", ids=outb.ids[len(bank0.ids):], group=outb.group[len(bank0.ids):], T=outb.T[len(bank0.ids):])
r = df[df.group.isin(list(wbad))]
print("D per masked tetrode: clusters, events:", {int(g): (len(x), int(x.n.sum())) for g, x in r.groupby("group")})
print("D events within 1 ms of a junction (on either side):", int(r.near_junction.sum()))
print("D added:", df[df.added][["new_id", "group", "n", "snr", "best_cos"]].round(3).to_dict("records"))
ref = {"run": {"ids": bank.ids[~np.isin(bank.ids, bank0.ids)], "group": bank.group[~np.isin(bank.ids, bank0.ids)], "T": bank.T[~np.isin(bank.ids, bank0.ids)]}}
for t in "BC":
    ref[t] = dict(np.load(cmp / f"added_{t}.npz"))
z = np.load(cmp / "added_D.npz")
for i, did in enumerate(z["ids"]):
    g, t = z["group"][i], z["T"][i]
    near = {}
    for k, rr in ref.items():
        m = np.asarray(rr["group"]) == g
        cs = [(cosine_from_templates(t, rt, max_shift_samples=10), int(x)) for rt, x in zip(np.asarray(rr["T"])[m], np.asarray(rr["ids"])[m])]
        c = max(cs, default=(np.nan, -1)); near[k] = f"{c[1]} ({c[0]:.3f})"
    print(f"D {did} group {g}: nearest additions {near}")
