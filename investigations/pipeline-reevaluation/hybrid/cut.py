"""Cut each donor's spikes from its own recording, ready to add to TTM-003-SD1's raw traces (README.md).

For each donor session the raw store (without the main sort's dropped channels) is high-passed at DONOR_HP
and given the main sort's aligned median reference (its wire timing), so the spikes are aligned as that
session's sort saw them, with every frequency up to the headstage's own cutoff. Donor spikes are the main
sort's accepted spikes from DONOR_START_S on, for as long as the target recording. A spike is used when
[frame - PRE, frame + POST) meets neither a bad period of its tetrode nor a laser pulse (onset to
PULSE_POST_MS after offset); overlapping cuts of one unit are merged into one segment, so no spike is
added twice. Each segment is tapered (TAPER samples each end), its wires permuted onto the target tetrode
(donors.csv), padded with PAD zeros each side and shifted on each target wire by minus that wire's shift in
SD1's wire timing (the window the segment starts in), so SD1's own alignment puts it back.

Truth: the donor's accepted spikes whose frame lies in the untapered part of a segment, moved by
-DONOR_START_S to target frames.

Writes OUT/donors/<name>.npz (start, length, offset, channels, truth, donor_frame) and <name>.data.npy.
~/projects/ttm-ws/.venv/bin/python cut.py WORKERS [SECONDS]"""
import multiprocessing as mp
import os
import sys
import time

sys.dont_write_bytecode = True
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMBA_NUM_THREADS"):
    os.environ[v] = "1"

import numpy as np
import pandas as pd

import hyb

CHUNK_S = 10
_rec = {}


def donor_recording(exp):
    if exp not in _rec:
        import spikeinterface as si
        import spikeinterface.preprocessing as spre
        from ttm.reference import aligned_median_reference

        st = si.read_zarr(hyb.store_path(exp))
        st.reset_times()
        st = st.remove_channels(hyb.dropped(exp))
        tm = dict(np.load(f"{hyb.main_run(exp)}/wire_timing.npz"))
        assert list(tm["channel_ids"]) == [str(c) for c in st.channel_ids]
        hp = spre.highpass_filter(st, freq_min=hyb.DONOR_HP, dtype="float32")
        _rec[exp] = aligned_median_reference(hp, tm, dtype="float32")
    return _rec[exp]


def work(job):
    """One chunk of one donor session: every donor's segments that start in it, mapped to the target."""
    from spikeinterface.preprocessing.phase_shift import apply_frequency_shift

    exp, c0, c1, specs = job
    rec = donor_recording(exp)
    ends = [s["seg_e"][(s["seg_s"] >= c0) & (s["seg_s"] < c1)] for s in specs]
    hi = max([c1] + [int(e.max()) for e in ends if len(e)])
    x = rec.get_traces(start_frame=c0, end_frame=hi)
    out = []
    for s in specs:
        m = (s["seg_s"] >= c0) & (s["seg_s"] < c1)
        starts, lens, data = [], [], []
        for a, b in zip(s["seg_s"][m], s["seg_e"][m]):
            seg = x[a - c0 : b - c0][:, s["donor_ch"]].astype(np.float64) * hyb.taper(b - a)[:, None]
            seg = seg[:, s["perm"]]
            pad = np.zeros((b - a + 2 * hyb.PAD, 4))
            pad[hyb.PAD : hyb.PAD + b - a] = seg
            t0 = a - s["offset"] - hyb.PAD
            k = int(np.searchsorted(s["tstarts"], t0, side="right") - 1)
            pad = apply_frequency_shift(pad, -s["tshifts"][k], axis=0)
            starts.append(t0); lens.append(len(pad)); data.append(pad.astype(np.float32))
        out.append((np.array(starts, np.int64), np.array(lens, np.int64),
                    np.concatenate(data) if data else np.zeros((0, 4), np.float32)))
    return out


def plan(d, n_target, target_ch, tm_target):
    """Per donor session: the donors' segments, truth and mapping."""
    import spikeinterface as si

    by = {}
    for exp in hyb.DONORS:
        rows = d[d.session == exp]
        if not len(rows):
            continue
        so = si.load(f"{hyb.main_run(exp)}/sorting")
        st = si.read_zarr(hyb.store_path(exp)).remove_channels(hyb.dropped(exp))
        cid = [str(c) for c in st.channel_ids]
        off = int(hyb.DONOR_START_S * hyb.FS)
        specs = []
        for _, r in rows.iterrows():
            t = np.sort(so.get_unit_spike_train(r.unit)).astype(np.int64)
            ex_s, ex_e = hyb.excluded(exp, int(r.group))
            lo, hi = off + hyb.PRE + hyb.PAD, off + n_target - hyb.POST - hyb.PAD
            tw = t[(t >= lo) & (t < hi)]
            keep = tw[~hyb.overlaps(tw - hyb.PRE, hyb.PRE + hyb.POST, ex_s, ex_e)]
            s0, s1 = hyb.merge([(int(u) - hyb.PRE, int(u) + hyb.POST) for u in keep])
            j = np.searchsorted(s0, t, side="right") - 1
            core = (j >= 0) & (t >= s0[np.clip(j, 0, None)] + hyb.TAPER) & (t < s1[np.clip(j, 0, None)] - hyb.TAPER)
            truth = t[core]
            dch = [cid.index(str(c)) for c in hyb.group_channels(st, int(r.group))]
            tgt = target_ch[int(r.target_group)]
            tsh = tm_target["shifts"][:, [list(tm_target["channel_ids"]).index(c) for c in tgt]]
            specs.append(dict(name=r["name"], seg_s=s0, seg_e=s1, donor_ch=dch, perm=np.array(list(map(int, r.perm.split()))),
                              offset=off, tstarts=tm_target["starts"], tshifts=tsh, truth=truth, target_ch=tgt,
                              n_window=len(tw), n_kept=len(keep)))
            print(f"{r['name']} {exp} unit {r.unit} tetrode {r.group} -> {r.target_group}: {len(tw)} spikes in the "
                  f"stretch, {len(keep)} used, {len(truth)} in truth, {len(s0)} segments, "
                  f"{(s1 - s0).sum() / n_target:.3f} of the target's samples", flush=True)
        by[exp] = specs
    return by


def main():
    import spikeinterface as si

    workers = int(sys.argv[1])
    d = pd.read_csv(f"{hyb.HERE}/donors.csv")
    st = si.read_zarr(hyb.store_path(hyb.TARGET)).remove_channels(hyb.dropped(hyb.TARGET))
    n_target = st.get_num_frames() if len(sys.argv) < 3 else int(float(sys.argv[2]) * hyb.FS)
    target_ch = {int(g): [str(c) for c in hyb.group_channels(st, int(g))] for g in d.target_group.unique()}
    tm = dict(np.load(f"{hyb.main_run(hyb.TARGET)}/wire_timing.npz"))
    tm["channel_ids"] = [str(c) for c in tm["channel_ids"]]
    by = plan(d, n_target, target_ch, tm)
    os.makedirs(f"{hyb.OUT}/donors", exist_ok=True)
    for exp, specs in by.items():
        off = specs[0]["offset"]
        step = CHUNK_S * hyb.FS
        keys = ("donor_ch", "perm", "offset", "tstarts", "tshifts")

        def sub(c0, c1):
            out = []
            for s in specs:
                m = (s["seg_s"] >= c0) & (s["seg_s"] < c1)
                out.append(dict({k: s[k] for k in keys}, seg_s=s["seg_s"][m], seg_e=s["seg_e"][m]))
            return out

        jobs = [(exp, c, min(c + step, off + n_target), sub(c, min(c + step, off + n_target)))
                for c in range(off, off + n_target, step)]
        t0 = time.time()
        parts = [[] for _ in specs]
        with mp.get_context("spawn").Pool(workers) as pool:
            for i, res in enumerate(pool.imap(work, jobs, chunksize=1)):
                for k, r in enumerate(res):
                    parts[k].append(r)
                if i % 200 == 0:
                    print(f"{exp}: chunk {i + 1}/{len(jobs)} in {(time.time() - t0) / 60:.1f} min", flush=True)
        for k, s in enumerate(specs):
            starts = np.concatenate([p[0] for p in parts[k]])
            lens = np.concatenate([p[1] for p in parts[k]])
            data = np.concatenate([p[2] for p in parts[k]])
            assert np.all(np.diff(starts) > 0) and len(starts) == len(s["seg_s"])
            offs = np.concatenate([[0], np.cumsum(lens)[:-1]])
            base = f"{hyb.OUT}/donors/{s['name']}"
            np.save(f"{base}.data.npy", data)
            np.savez(f"{base}.npz", start=starts, length=lens, offset=offs, channels=np.array(s["target_ch"]),
                     truth=s["truth"] - off, donor_frame=s["truth"], n_target=n_target)
            print(f"{s['name']}: {len(starts)} segments, {data.nbytes / 1e9:.2f} GB", flush=True)
        print(f"{exp} done in {(time.time() - t0) / 60:.1f} min", flush=True)


if __name__ == "__main__":
    main()
