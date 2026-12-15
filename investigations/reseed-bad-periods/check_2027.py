"""Run unit 2027 (A's cluster 68, TT13) in TTM-002-48H's re-seed after window 84: its events' peaks in
MountainSort5's whitening of TT13, and how many of them B's and D's sorts keep. Event times are compared at
their trough (the minimum over the four wires within 40 samples of the time the sort reports), since
MountainSort5's scheme 2 reports each event shifted by its cluster's alignment offset."""
import json, numpy as np, spikeinterface.preprocessing as spre
from ttm import carry as cr
run = "/nvme/neuropixels/tetrode_data/2026-09-24_09-03-22/sortings_carry/main"
cmp = "/ssd-raid0/neuropixels/tetrode_data/2026-09-24_09-03-22/sortings_carry/reseedfix_test/cmp_w84"
plain = cr.open_sorting_recording("/ssd-raid0/neuropixels/tetrode_data/2026-09-24_09-03-22/sortings_carry/reseedfix_test/w84")
fs = plain.get_sampling_frequency(); a = 84 * int(1800 * fs); n = plain.get_num_frames()
groups = np.asarray(plain.get_property("group")).astype(int)
info = json.loads(open(run + "/carry_params.json").read())["inputs"]
wbad = cr.window_bad_periods(cr.read_bad_periods(info["bad_periods"], fs), a, a + n)
P = cr.CarryParams()
G = 12


def group_train(S):
    g = np.asarray(S.get_property("group")).astype(int)
    return np.sort(np.concatenate([S.get_unit_spike_train(u) for u in S.unit_ids[g == G]]))


def outside(t, pad=30):
    keep = np.ones(t.size, bool)
    for s, e in wbad[G]:
        keep &= ~((t >= s - pad) & (t < e + pad))
    return keep


A = cr.sort_window(None, run + "/reseed_sorts/reseed_w84", P)
B = cr.sort_window(None, cmp + "/B_masked", P)
Dg = cr.sort_window(None, cmp + "/D_cut/g12", P)
st = cr.clean_stretches(n, wbad[G])
cum = np.r_[0, np.cumsum(st[:, 1] - st[:, 0])]
f = group_train(Dg)
k = np.searchsorted(cum, f, side="right") - 1
d_t = np.sort(st[k, 0] + (f - cum[k]))
a27 = A.get_unit_spike_train(68)
a27c = a27[outside(a27)]
b_t = group_train(B)
b_out = b_t[outside(b_t)]

chans = [c for c, g in zip(plain.channel_ids, groups) if g == G]
w = spre.whiten(plain.select_channels(chans), dtype="float32", seed=P.whitening_seed)
X = w.get_traces().min(axis=1)


def troughs(t, R=40):
    t = t[(t >= R) & (t < n - R - 1)]
    idx = t[:, None] + np.arange(-R, R + 1)[None]
    seg = X[idx]
    return t + seg.argmin(axis=1) - R, -seg.min(axis=1)


tr27, pk27 = troughs(a27c)
off = tr27 - a27c[(a27c >= 40) & (a27c < n - 41)]
print(f"A cluster 68 (run unit 2027): {a27.size} events, {a27c.size} clear of bad periods")
print(f"  trough minus reported time (samples), percentiles 5/25/50/75/95: {np.percentile(off, [5, 25, 50, 75, 95])}")
print(f"  peak at the trough in MS5's whitening: median {np.median(pk27):.2f}, fraction over 4.5 {np.mean(pk27 > 4.5):.3f}")
_, pkb = troughs(b_out)
print(f"B's TT13 events outside the replaced stretches: {b_out.size}, peak median {np.median(pkb):.2f}")
for name, other in (("B", b_out), ("D", d_t)):
    to, _ = troughs(other)
    to = np.sort(to)
    i = np.clip(np.searchsorted(to, tr27), 1, len(to) - 1)
    hit = np.minimum(np.abs(to[i - 1] - tr27), np.abs(to[i] - tr27)) <= 9
    j = np.clip(np.searchsorted(other, a27c), 1, len(other) - 1)
    hit_r = np.minimum(np.abs(other[j - 1] - a27c), np.abs(other[j] - a27c)) <= 9
    print(f"{name}'s sort keeps {int(hit.sum())} of the {tr27.size} with a trough within 0.3 ms "
          f"({int(hit_r.sum())} by reported time within 0.3 ms)")
for name, S, mapf in (("B", B, None), ("D", Dg, lambda t: st[np.searchsorted(cum, t, side="right") - 1, 0]
                                               + (t - cum[np.searchsorted(cum, t, side="right") - 1]))):
    g = np.asarray(S.get_property("group")).astype(int)
    rows = []
    for u in S.unit_ids[g == G]:
        t = S.get_unit_spike_train(u)
        if mapf is not None:
            t = mapf(t)
        t = t[outside(t)]
        if not t.size:
            continue
        to, _ = troughs(np.sort(t))
        to = np.sort(to)
        i = np.clip(np.searchsorted(to, tr27), 1, len(to) - 1)
        hit = int((np.minimum(np.abs(to[i - 1] - tr27), np.abs(to[i] - tr27)) <= 9).sum())
        if hit:
            rows.append((hit, int(u), t.size))
    for hit, u, size in sorted(rows, reverse=True)[:4]:
        print(f"  {name} cluster {u}: {hit} of 2027's events, {size} events outside bad periods")
