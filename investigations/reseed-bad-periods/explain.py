"""For each A addition that became a real unit, the closest cluster of B and of C on its tetrode, with why it was
not added (snr, spike count, or cosine to the bank). args: run_dir window_binary window out_dir"""
import sys, ast, re, json, pathlib, numpy as np, pandas as pd, spikeinterface as si
from ttm import carry as cr
from ttm.tracking import cosine_from_templates, to_int_numpy_sorting
run, wbin, w, out = pathlib.Path(sys.argv[1]), sys.argv[2], int(sys.argv[3]), pathlib.Path(sys.argv[4])
params = cr.CarryParams()
plain = cr.open_sorting_recording(wbin); fs = plain.get_sampling_frequency()
W = np.load(run / "whitening.npz")["W"]; white = cr.whitened_recording(plain, W)
groups = np.asarray(plain.get_property("group")).astype(int)
info = json.loads((run / "carry_params.json").read_text())["inputs"]
bad = cr.read_bad_periods(info["bad_periods"], fs)
a = w * int(params.window_s * fs); wbad = cr.window_bad_periods(bad, a, a + plain.get_num_frames())
noise_w = cr.channel_noise(white, wbad, chunk_s=params.seed_noise_chunk_s)
bank = cr.Bank.load(run / "carry" / f"bank_w{w:02d}.npz")
A = cr.sort_window(None, run / "reseed_sorts" / f"reseed_w{w}", params)
Bm = cr.sort_window(None, out / "B_masked", params)
ga = np.asarray(A.get_property("group")).astype(int)
trains = {}
for u, g in zip(A.unit_ids, ga):
    st = A.get_unit_spike_train(u); m = np.zeros(st.size, bool)
    for s, e in wbad.get(int(g), []): m |= (st >= s) & (st < e)
    trains[int(u)] = st[~m]
C = si.NumpySorting.from_unit_dict([trains], sampling_frequency=fs); C.set_property("group", ga)
C = C.select_units([u for u in C.unit_ids if len(C.get_unit_spike_train(u)) > 0])
real = {2024: 3, 2027: 12, 2030: 12, 2031: 12, 2050: 13, 2026: 11, 2029: 12, 2064: 14, 2065: 14}
log = (run / "ttm-sort.log").read_text()
added = ast.literal_eval(re.search(rf"reseed after window {w}: \+\d+ units (\[.*\])", log)[1])
pre = ~np.isin(bank.ids, [u for u, _, _ in added])
def tdict(s):
    d, snr = cr.unit_templates(s, white, n_jobs=16, with_snr=True, seed=params.template_seed, noise=noise_w)
    g = np.asarray(s.get_property("group")).astype(int)
    return [(u, int(gg), d[i][:, groups == gg], float(snr[i]), len(s.get_unit_spike_train(u))) for i, (u, gg) in enumerate(zip(s.unit_ids, g))]
TA = {u: t for u, t in zip([2000 + i for i in range(0)], [])}
ids_run = dict((i, t) for i, t in zip(bank.ids, bank.T))
tb = {k: tdict(s) for k, s in (("B", Bm), ("C", C))}
def bestbank(t, g):
    return max(cosine_from_templates(t, bt[:, :t.shape[1]], max_shift_samples=10) for bt in bank.T[pre & (bank.group == g)])
for rid, g in real.items():
    tr = ids_run[rid][:, :int((groups == g).sum())]
    line = [f"unit {rid} (group {g}):"]
    for k in "BC":
        cands = [(cosine_from_templates(t, tr, max_shift_samples=10), u, t, snr, n) for u, gg, t, snr, n in tb[k] if gg == g]
        if not cands:
            line.append(f"{k}: tetrode as in A (no bad periods)")
            continue
        cs, u, t, snr, n = max(cands, key=lambda x: x[0])
        bb = bestbank(t, g)
        why = ("snr" if snr < params.seed_min_snr else "spikes" if n < params.seed_min_spikes else
               "in bank" if bb >= params.reseed_add_cos else "added")
        line.append(f"{k}: cos {cs:.3f} to cluster {u} (n {n}, snr {snr:.2f}, best cos to bank {bb:.3f}) -> {why}")
    print("  ".join(line))
