"""Replays one tetrode's scoring, admission and template rebuild in one carry window (ttm.carry._tetrode_job)
from the fits the carry stored, under candidate guard rules for large amplitudes, and compares each with
the replay's rule (replay_rebuild.py: over 10 times the median of the unit's accepted fits in the window,
set to that median).

Rules (name: flagged -> set to):
  same_window   a > 10 x median of the unit's accepted fits in this window -> that median
  prev_window   a > 10 x median of the unit's accepted fits in the previous window -> that median
                (the fixed rule for a unit without one)
  fixed_to_1    a > 10 -> 1
  fixed_to_10   a > 10 -> 10
  none          stored amplitudes

Per rule and unit: fits flagged, accepted fits, the rebuilt template's norm against the norm before the
window, and the relative difference between its template and same_window's. Per rule: the share of the
tetrode's fits whose reason equals same_window's.

Arguments: experiment, window, tetrode (1-based), output CSV."""
import json
import sys

import numpy as np
import pandas as pd

from ttm import carry as cr

TD = "/nvme/neuropixels/tetrode_data"
S = {"TTM-003-48H": "2026-10-20_09-02-12", "TTM-003-48H-2": "2026-11-03_09-01-38"}
EXP, W_, TT, OUT = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), sys.argv[4]
g = TT - 1
run = f"{TD}/{S[EXP]}/sortings_carry/main"
cp_ = json.load(open(f"{run}/carry_params.json"))
params = cr.CarryParams(**cr._params_dict(cp_["params"]))
inp = cp_["inputs"]
drop = [c.strip(" '") for c in inp["dropped_channels"].strip("[]").split(",") if c.strip()]
W = np.load(f"{run}/whitening.npz")["W"]
rec = cr.open_sorting_recording(f"{run}/binary", drop)
fs = rec.get_sampling_frequency()
pulses = cr.read_pulses(inp["pulses"], fs) if inp["pulses"] != "None" else None
bad = cr.read_bad_periods(inp["bad_periods"], fs) if inp["bad_periods"] != "None" else {}
nch = int((np.asarray(rec.get_property("group")).astype(int) == g).sum())
win_frames = int(params.window_s * fs)
a0, b0 = W_ * win_frames, min((W_ + 1) * win_frames, rec.get_num_frames())
zb = np.load(f"{run}/carry/bankin_w{W_:02d}.npz")
gi = np.flatnonzero(zb["group"] == g)
ids = zb["ids"][gi]
T = zb["T"][gi][:, :, :nch]


def load(w):
    z = np.load(f"{run}/carry/spikes_w{w:02d}.npz")
    m = np.isin(z["unit"], ids)
    reason = (z["reason_carry"] if "reason_carry" in z.files else z["reason"])[m]
    return z, m, reason


z, m, carry_reason = load(W_)
frames, units, amps = z["frame"][m].astype(np.int64), z["unit"][m], z["a"][m].astype(np.float64)
local = np.searchsorted(ids, units)
assert np.all(ids[local] == units)
acc0 = carry_reason == 0
med_same = pd.Series(amps[acc0]).groupby(units[acc0]).median()
zp, mp, rp = load(W_ - 1)
ap_, up_ = zp["a"][mp].astype(np.float64), zp["unit"][mp]
med_prev = pd.Series(ap_[rp == 0]).groupby(up_[rp == 0]).median()
ms = pd.Series(units).map(med_same).to_numpy()
mprev = pd.Series(units).map(med_prev).to_numpy()


def rule(name):
    if name == "none":
        return np.zeros(amps.size, bool), amps
    if name == "same_window":
        flag = amps > 10 * ms
        return flag, np.where(flag, ms, amps)
    if name == "prev_window":
        has = np.isfinite(mprev)
        flag = np.where(has, amps > 10 * mprev, amps > 10)
        return flag, np.where(flag, np.where(has, mprev, 1.0), amps)
    if name == "fixed_to_1":
        flag = amps > 10
        return flag, np.where(flag, 1.0, amps)
    if name == "fixed_to_10":
        flag = amps > 10
        return flag, np.where(flag, 10.0, amps)
    raise ValueError(name)


res = {}
for name in ("same_window", "prev_window", "fixed_to_1", "fixed_to_10", "none"):
    flag, aa = rule(name)
    r = cr._tetrode_job(f"{run}/binary", W, drop, g, a0, b0, frames, local, aa, T, zb["sigma"][gi], params, pulses,
                        bad.get(g, []), W_)
    res[name] = (flag, r)
    print(f"{EXP} w{W_} TT{TT} {name}: {int(flag.sum())} flagged, {int((r['reason'] == 0).sum())} accepted", flush=True)
ref_reason, ref_T = res["same_window"][1]["reason"], res["same_window"][1]["newT"]
rows = []
for name, (flag, r) in res.items():
    same = float((r["reason"] == ref_reason).mean())
    for k, u in enumerate(ids):
        old = T[k].astype(np.float64)
        new = r["newT"][k]
        ok = np.isfinite(new).all() and np.isfinite(ref_T[k]).all()
        rows.append({"exp": EXP, "w": W_, "tetrode": TT, "rule": name, "unit": int(u),
                     "flagged": int((flag & (local == k)).sum()),
                     "accepted": int(((r["reason"] == 0) & (local == k)).sum()),
                     "reason_equal_to_same_window": same,
                     "median_same": float(med_same.get(u, np.nan)), "median_prev": float(med_prev.get(u, np.nan)),
                     "norm_ratio": float(np.linalg.norm(new) / np.linalg.norm(old)) if np.isfinite(new).all() else np.nan,
                     "vs_same_window": float(np.linalg.norm(new - ref_T[k]) / np.linalg.norm(ref_T[k])) if ok else np.nan})
d = pd.DataFrame(rows)
d.to_csv(OUT, index=False, float_format="%.6g")
pd.set_option("display.width", 220)
print(d[d.flagged.groupby([d.rule]).transform("sum") >= 0].to_string(index=False))
