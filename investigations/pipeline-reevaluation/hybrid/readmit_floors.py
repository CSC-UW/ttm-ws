"""Replay a finished carry's admission with other floors, on the fits and scores it saved, for score.py.

Each window's fits are given to ttm.carry.admit per tetrode, as tetrode_window gives them, with the run's
CarryParams changed by the overrides; the templates are the run's, so what the floors would have done to the
template updates is not replayed. With no override the replay must give back the saved reasons exactly
(checked). Writes OUT/replay/<TAG>/carry/ (spikes_wNN.npz with frame, unit, reason; the run's bank files).
~/projects/ttm-ws/.venv/bin/python readmit_floors.py RUN_DIR TAG [key=value ...]   e.g. cos_floor=0.3"""
import dataclasses
import glob
import json
import os
import shutil
import sys

sys.dont_write_bytecode = True

import numpy as np

import hyb


def main():
    from ttm import carry as cr

    run, tag = sys.argv[1], sys.argv[2]
    over = {k: float(v) for k, v in (s.split("=") for s in sys.argv[3:])}
    cp_ = json.load(open(f"{run}/carry_params.json"))
    base = cr.CarryParams(**cp_["params"])
    params = dataclasses.replace(base, **over)
    inp = cp_["inputs"]
    fs = float(hyb.FS)
    ppath = inp["pulses"] if os.path.isabs(str(inp["pulses"])) else f"{hyb.TTM_WS}/{inp['pulses']}"
    pulses = cr.read_pulses(ppath, fs) if inp["pulses"] not in (None, "None") else None
    bad = cr.read_bad_periods(inp["bad_periods"], fs) if inp["bad_periods"] not in (None, "None") else {}
    n_total = int(round(json.load(open(f"{os.path.dirname(inp['binary'])}/hybrid.json"))["seconds"] * fs)) \
        if os.path.exists(f"{os.path.dirname(inp['binary'])}/hybrid.json") else None
    out = f"{hyb.OUT}/replay/{tag}/carry"
    os.makedirs(out, exist_ok=True)
    win = int(params.window_s * fs)
    changed = 0
    for f in sorted(glob.glob(f"{run}/carry/spikes_w*.npz")):
        w = int(os.path.basename(f)[8:10])
        z = np.load(f)
        bk = np.load(f"{run}/carry/bankin_w{w:02d}.npz")
        ids, group = bk["ids"], bk["group"]
        ci = np.searchsorted(ids, z["unit"]) if np.all(np.diff(ids) > 0) else np.array([list(ids).index(u) for u in z["unit"]])
        a0 = w * win
        n_frames = min(win, n_total - a0) if n_total else win
        reason = np.full(len(z["frame"]), -1, np.int8)
        for g in np.unique(group):
            gi = np.flatnonzero(group == g)
            m = np.flatnonzero(group[ci] == g)
            o = m[np.argsort(z["frame"][m], kind="stable")]
            r, _ = cr.admit(z["frame"][o], np.searchsorted(gi, ci[o]), z["a"][o], z["snr"][o], z["cos_pl"][o], len(gi),
                            params, fs=fs, a=a0, n_frames=n_frames, pulses=pulses, bad=bad.get(int(g), []))
            reason[o] = r
        assert (reason >= 0).all()
        if not over:
            assert np.array_equal(reason, z["reason"]), f"window {w}: replay differs from the saved reasons"
        changed += int((reason != z["reason"]).sum())
        np.savez(f"{out}/spikes_w{w:02d}.npz", frame=z["frame"], unit=z["unit"], reason=reason)
        for k in ("bankin", "bank"):
            shutil.copy(f"{run}/carry/{k}_w{w:02d}.npz", out)
    json.dump(dict(run=run, overrides=over), open(f"{hyb.OUT}/replay/{tag}/replay.json", "w"))
    print(f"{tag}: {over or 'production floors (reproduced)'}; {changed:,} fits change reason", flush=True)


if __name__ == "__main__":
    main()
