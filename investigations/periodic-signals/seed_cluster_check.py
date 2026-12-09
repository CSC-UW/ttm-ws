"""The seed stage's MountainSort5 clusters on one tetrode of 48H's first 30 min, in main's seed sort
and in the subtracted run's: each cluster's mean waveform on both binaries at the same spike times,
the mean of what the subtraction removed (main/binary minus subtracted/binary) at those times, each
channel's noise (MAD) on both binaries, and the share of each of main's clusters' spikes within 5
samples of each subtracted cluster's. With --timing C, cluster C of main's: the phase of its spikes
in the 300-sample cycle, its intervals against the 20.07 Hz bursts' period, and the units of main's window 0 that hold its spikes.
~/projects/ttm-ws/.venv/bin/python seed_cluster_check.py GROUP [--timing C]"""
import argparse
import dataclasses
import json
import pathlib

import numpy as np
import ttm.carry as cr

D = pathlib.Path("/nvme/neuropixels/tetrode_data/2026-10-20_09-02-12/sortings_carry")


def seed_sort(run):
    info = json.loads((D / run / "carry_params.json").read_text())
    known = {f.name for f in dataclasses.fields(cr.CarryParams)}
    P = cr.CarryParams(**{k: v for k, v in info["params"].items() if k in known})
    rec = cr.open_sorting_recording(info["inputs"]["binary"])
    win0 = rec.frame_slice(0, int(P.window_s * rec.get_sampling_frequency()))
    win0.reset_times()
    return win0, cr.sort_window(win0, D / run / "seed_sort", P)


def clusters(sorting, g):
    grp = np.asarray(sorting.get_property("group")).astype(int)
    return {int(u): np.asarray(sorting.get_unit_spike_train(u)) for u, gg in zip(sorting.unit_ids, grp) if gg == g}


def snippets(X, t, before=30, after=60):
    t = t[(t >= before) & (t < len(X) - after)]
    return X[t[:, None] + np.arange(-before, after)[None, :]]


def mad(X):
    return np.median(np.abs(X - np.median(X, 0)), 0) / 0.6745


def near(t1, t2, tol=5):
    if not len(t1) or not len(t2):
        return 0.0
    j = np.searchsorted(t2, t1)
    d = np.minimum(np.abs(t1 - t2[np.clip(j, 0, len(t2) - 1)]), np.abs(t1 - t2[np.clip(j - 1, 0, len(t2) - 1)]))
    return float((d <= tol).mean())


def main(a):
    wm, sm = seed_sort("main")
    ws, ss = seed_sort("subtracted")
    grp = np.asarray(wm.get_property("group")).astype(int)
    ch = wm.channel_ids[grp == a.group]
    Xm = wm.get_traces(channel_ids=ch).astype(np.float32)
    Xs = ws.get_traces(channel_ids=ch).astype(np.float32)
    dX = Xm - Xs
    print(f"TT{a.group + 1}, channels {[str(c) for c in ch]}, first {len(Xm)} frames")
    print("noise on main/binary      ", np.round(mad(Xm[::10]), 1))
    print("noise on subtracted/binary", np.round(mad(Xs[::10]), 1))
    print("rms removed               ", np.round(np.sqrt((dX[::10] ** 2).mean(0)), 1))
    cm, cs = clusters(sm, a.group), clusters(ss, a.group)
    for name, cl in (("main", cm), ("subtracted", cs)):
        print(f"{name}'s clusters: spikes; peak on main/binary and on subtracted/binary at the same times; cosine "
              "of the two means; largest |mean removed|")
        for u, t in cl.items():
            Tm, Ts, Td = (snippets(X, t).mean(0) for X in (Xm, Xs, dX))
            cos = (Tm * Ts).sum() / np.linalg.norm(Tm) / np.linalg.norm(Ts)
            pk = np.unravel_index(np.argmax(np.abs(Tm)), Tm.shape)
            print(f"  {u}: {len(t)}; {Tm[pk]:.0f} and {Ts[pk]:.0f} on {ch[pk[1]]}; {cos:.4f}; {np.abs(Td).max():.1f}")
    print("share of each of main's clusters' spikes within 5 samples of each subtracted cluster's")
    print("       " + " ".join(f"{v:>6}" for v in cs))
    for u, t in cm.items():
        print(f"  {u:>4} " + " ".join(f"{near(t, cs[v]):6.2f}" for v in cs))
    if a.timing is not None:
        t = cm[a.timing]
        iv = np.diff(t)
        print(f"main's cluster {a.timing}: phase in the 300-sample cycle (30 bins)",
              np.histogram(t % 300, 30, (0, 300))[0].tolist())
        period = 30000 / 20.07
        off = np.abs(iv - np.round(iv / period) * period)
        print(f"  median interval {np.median(iv):.0f} frames; share of intervals within 30 frames of a multiple of "
              f"the bursts' {period:.1f} {np.mean(off < 30):.3f} (by chance {60 / period:.3f})")
        z = np.load(D / "main" / "carry" / "spikes_w00.npz")
        acc = z["reason"] == 0
        for u in np.unique(z["unit"][acc]):
            tu = np.sort(z["frame"][acc & (z["unit"] == u)])
            if near(t, tu) > 0.05 or near(tu, t) > 0.05:
                print(f"  main's unit {u} in window 0: {len(tu)} spikes; share of the cluster's in it {near(t, tu):.2f}; "
                      f"share of its near the cluster's {near(tu, t):.3f}; largest |mean removed| at its spikes "
                      f"{np.abs(snippets(dX, tu).mean(0)).max():.1f}")


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("group", type=int, help="tetrode index (TT1 is 0)")
    ap.add_argument("--timing", type=int, default=None, help="one of main's clusters on it")
    main(ap.parse_args())
