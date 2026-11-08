"""Replays one tetrode's scoring, admission and template rebuild in one carry window (ttm.carry._tetrode_job)
from the fits the carry stored, once with the stored amplitudes and once with every fit over 10 times its
unit's median accepted amplitude in the window set to that median. Reports, per run, the share of the
tetrode's fits whose reason code equals the carry's own (reason_carry) and the accepted count, and per unit
the rebuilt template's norm and its change against the bank the carry saved after the window.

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
params = cr.CarryParams(**cp_["params"])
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
saved = cr.Bank.load(f"{run}/carry/bank_w{W_:02d}.npz")
z = np.load(f"{run}/carry/spikes_w{W_:02d}.npz")
m = np.isin(z["unit"], ids)
frames, units, amps = z["frame"][m].astype(np.int64), z["unit"][m], z["a"][m].astype(np.float64)
local = np.searchsorted(ids, units) if np.all(np.diff(ids) > 0) else np.array([np.flatnonzero(ids == u)[0] for u in units])
carry_reason = (z["reason_carry"] if "reason_carry" in z.files else z["reason"])[m]
acc0 = carry_reason == 0
med = pd.Series(amps[acc0]).groupby(local[acc0]).median()
med_of = med.reindex(local).to_numpy()
large = amps > 10 * med_of
fixed = np.where(large, med_of, amps)
print(f"{EXP} w{W_} TT{TT}: {frames.size} fits, {int(large.sum())} over 10 times their unit's median", flush=True)
rows = []
res = {}
for name, aa in (("stored", amps), ("large_set_to_median", fixed)):
    r = cr._tetrode_job(f"{run}/binary", W, drop, g, a0, b0, frames, local, aa, T, zb["sigma"][gi], params, pulses,
                        bad.get(g, []), W_)
    res[name] = r
    same = float((r["reason"] == carry_reason).mean())
    summ = {"tetrode_fits": int(frames.size), "large_fits": int(large.sum()), "reason_equal_share": same,
            "tetrode_accepted": int((r["reason"] == 0).sum()), "tetrode_carry_accepted": int(acc0.sum())}
    print(f"  {name}: admission equal to the carry's for {same:.6f} of fits; accepted {int((r['reason'] == 0).sum())} "
          f"(carry {int(acc0.sum())})", flush=True)
    for k, u in enumerate(ids):
        old = T[k].astype(np.float64)
        new = r["newT"][k]
        ks = np.flatnonzero(saved.ids == u)
        sv = saved.T[ks[0]][:, :nch].astype(np.float64) if ks.size else np.full_like(old, np.nan)
        rows.append({"exp": EXP, "w": W_, "tetrode": TT, "run": name, **summ, "unit": int(u),
                     "accepted": int(((r["reason"] == 0) & (local == k)).sum()),
                     "carry_accepted": int((acc0 & (local == k)).sum()),
                     "rebuilt": bool(np.isfinite(new).all()), "norm_in": float(np.linalg.norm(old)),
                     "norm_out": float(np.linalg.norm(new)) if np.isfinite(new).all() else np.nan,
                     "norm_saved": float(np.linalg.norm(sv)),
                     "out_vs_saved": float(np.linalg.norm(new - sv) / np.linalg.norm(sv)) if np.isfinite(new).all() else np.nan})
d = pd.DataFrame(rows)
d.to_csv(OUT, index=False)
pd.set_option("display.width", 200)
print(d.to_string(index=False))
