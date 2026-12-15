"""Re-seed after one window three ways on a rebuilt window binary:
A as run (the run's saved MS5 sort), B MS5 on the window with each tetrode's bad periods replaced by noise
(ttm.bad_periods.MaskedPeriodsRecording), C A's clusters with spikes inside their tetrode's bad periods dropped.
args: run_dir window_binary window_index out_dir [validate_groups comma list]"""
import sys, re, ast, json, pathlib, numpy as np, pandas as pd, spikeinterface as si
from ttm import carry as cr
from ttm.bad_periods import MaskedPeriodsRecording
from ttm.tracking import cosine_from_templates, sort_chunk, to_int_numpy_sorting

run, wbin, w, out = pathlib.Path(sys.argv[1]), sys.argv[2], int(sys.argv[3]), pathlib.Path(sys.argv[4])
validate = [int(g) for g in sys.argv[5].split(",")] if len(sys.argv) > 5 and sys.argv[5] else []
out.mkdir(parents=True, exist_ok=True)
params = cr.CarryParams()
info = json.loads((run / "carry_params.json").read_text())["inputs"]
plain = cr.open_sorting_recording(wbin)
fs = plain.get_sampling_frequency()
W = np.load(run / "whitening.npz")["W"]
white = cr.whitened_recording(plain, W)
groups = np.asarray(plain.get_property("group")).astype(int)
win_frames = int(params.window_s * fs)
if plain.get_num_frames() > win_frames:
    a, b = w * win_frames, min((w + 1) * win_frames, plain.get_num_frames())
    plain = plain.frame_slice(a, b); plain.reset_times()
    white = cr.whitened_recording(plain, W)
else:
    a, b = w * win_frames, w * win_frames + plain.get_num_frames()
bad = cr.read_bad_periods(info["bad_periods"], fs) if info["bad_periods"] != "None" else {}
wbad = cr.window_bad_periods(bad, a, b)
print("bad s per group:", {g: round(sum(e - s for s, e in iv) / fs) for g, iv in wbad.items()})
log = (run / "ttm-sort.log").read_text()
added_run = ast.literal_eval(re.search(rf"reseed after window {w}: \+\d+ units (\[.*\])", log)[1])
added_ids = {u for u, _, _ in added_run}
bank = cr.Bank.load(run / "carry" / f"bank_w{w:02d}.npz")
keep = ~np.isin(bank.ids, list(added_ids))
bank0 = cr.Bank(bank.ids[keep], bank.group[keep], bank.T[keep])
print(f"bank before the re-seed: {len(bank0.ids)} units; the run added {len(added_run)}")

def sort_groups(rec, gs, d):
    chans = [c for c, g in zip(rec.channel_ids, groups) if g in gs]
    return to_int_numpy_sorting(sort_chunk(rec.select_channels(chans), d, whitening_seed=params.whitening_seed,
                                           detect_threshold=params.detect_threshold))

A = cr.sort_window(None, run / "reseed_sorts" / f"reseed_w{w}", params)
for g in validate:
    v = sort_groups(plain, [g], out / f"validate_g{g}")
    sa = A.select_units(A.unit_ids[np.asarray(A.get_property("group")) == g])
    same = v.get_num_units() == sa.get_num_units() and all(
        np.array_equal(v.get_unit_spike_train(u1), sa.get_unit_spike_train(u2)) for u1, u2 in zip(v.unit_ids, sa.unit_ids))
    print(f"validate group {g}: rebuilt {v.get_num_units()} units, run {sa.get_num_units()}, identical trains {same}")

bad_groups = sorted(wbad)
noise_p = cr.channel_noise(plain, wbad, chunk_s=0.5)
periods = [(s, e, np.flatnonzero(groups == g).tolist()) for g, iv in wbad.items() for s, e in iv]
masked = MaskedPeriodsRecording(plain, periods, mode="noise", noise_levels=noise_p, seed=0)
Bm = sort_groups(masked, bad_groups, out / "B_masked")
ga = np.asarray(A.get_property("group")).astype(int)
B = si.aggregate_units([A.select_units(A.unit_ids[~np.isin(ga, bad_groups)]), Bm])
B = to_int_numpy_sorting(B)
trains = {}
for u, g in zip(A.unit_ids, ga):
    st = A.get_unit_spike_train(u)
    iv = wbad.get(int(g), [])
    if iv:
        m = np.zeros(st.size, bool)
        for s, e in iv:
            m |= (st >= s) & (st < e)
        st = st[~m]
    trains[int(u)] = st
C = si.NumpySorting.from_unit_dict([trains], sampling_frequency=fs)
C.set_property("group", ga)

noise_w = cr.channel_noise(white, wbad, chunk_s=params.seed_noise_chunk_s)

def select(rs, tag):
    rs_g = np.asarray(rs.get_property("group")).astype(int)
    nsp_all = np.array([len(rs.get_unit_spike_train(u)) for u in rs.unit_ids])
    nonempty = rs.unit_ids[nsp_all > 0]
    rs2 = rs.select_units(nonempty)
    dense, snr = cr.unit_templates(rs2, white, n_jobs=16, with_snr=True, seed=params.template_seed, noise=noise_w)
    rg = np.asarray(rs2.get_property("group")).astype(int)
    outb = bank0.copy(); nid = max(2000, int(bank0.ids.max()) + 1); rows = []
    for j, cu in enumerate(rs2.unit_ids):
        st = rs2.get_unit_spike_train(cu); g = rg[j]
        inb = np.zeros(st.size, bool)
        for s, e in wbad.get(int(g), []):
            inb |= (st >= s) & (st < e)
        row = dict(tag=tag, cluster=int(cu), group=int(g), n=int(st.size), frac_bad=float(inb.mean()) if st.size else 0.0,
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
    df = pd.DataFrame(rows)
    np.savez(out / f"added_{tag}.npz", ids=outb.ids[len(bank0.ids):], group=outb.group[len(bank0.ids):], T=outb.T[len(bank0.ids):])
    return df

res = pd.concat([select(A, "A"), select(B, "B"), select(C, "C")])
res.to_csv(out / "clusters.csv", index=False)
for tag in "ABC":
    r = res[res.tag == tag]
    print(f"{tag}: {len(r)} clusters; added {int(r.added.sum())}; per group added "
          f"{r[r.added].groupby('group').size().to_dict()}; clusters per bad group "
          f"{r[r.group.isin(bad_groups)].groupby('group').size().to_dict()}")
print("run's additions per group:", pd.Series([g for _, g, _ in added_run]).value_counts().sort_index().to_dict())
