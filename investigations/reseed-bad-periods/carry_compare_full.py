"""Carry banks A (as run), B (noise fill), C (bad-period spikes dropped) and D (bad periods cut out; ids + 2000)
through windows w0+1 .. w0+nwin of a run's own binary, with the run's pulses and bad periods.
args: run_dir reseed_window nwin cmp_dir [banks to carry, default ABC]"""
import sys, ast, re, json, pathlib, numpy as np
from ttm import carry as cr
run, w, nwin, cmp = pathlib.Path(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]), pathlib.Path(sys.argv[4])
which = sys.argv[5] if len(sys.argv) > 5 else "ABC"
info = json.loads((run / "carry_params.json").read_text())
inp = info["inputs"]
params = cr.CarryParams(**cr._params_dict(info["params"]))
W = np.load(run / "whitening.npz")["W"]
drop = ast.literal_eval(inp["dropped_channels"])
rec = cr.open_sorting_recording(inp["binary"], drop); fs = rec.get_sampling_frequency()
bad = cr.read_bad_periods(inp["bad_periods"], fs) if inp["bad_periods"] != "None" else {}
pulses = cr.read_pulses(inp["pulses"], fs) if inp["pulses"] != "None" else None
log = (run / "ttm-sort.log").read_text()
added = ast.literal_eval(re.search(rf"reseed after window {w}: \+\d+ units (\[.*\])", log)[1])
bankA = cr.Bank.load(run / "carry" / f"bank_w{w:02d}.npz")
pre = ~np.isin(bankA.ids, [u for u, _, _ in added])
bank0 = cr.Bank(bankA.ids[pre], bankA.group[pre], bankA.T[pre])
banks = {"A": bankA}
for t in "BCD":
    if t not in which:
        continue
    z = np.load(cmp / f"added_{t}.npz")
    banks[t] = cr.Bank(np.r_[bank0.ids, z["ids"] + (2000 if t == "D" else 1000)], np.r_[bank0.group, z["group"]], np.concatenate([bank0.T, z["T"]]))
for t, b in banks.items():
    if t not in which:
        continue
    cr.run_carry(inp["binary"], W, b, cmp / f"carry_{t}", params=params, windows=range(w + 1, w + 1 + nwin), pulses=pulses,
                 bad_periods=bad, reseed_dir=cmp / f"reseed_{t}", drop_channel_ids=drop, n_jobs=16, workers=8)
a = np.load(cmp / "carry_A" / f"spikes_w{w + 1:02d}.npz"); r = np.load(run / "carry" / f"spikes_w{w + 1:02d}.npz")
oa, orr = np.lexsort((a["reason"], a["unit"], a["frame"])), np.lexsort((r["reason"], r["unit"], r["frame"]))
same = a["frame"].size == r["frame"].size and all(np.array_equal(a[k][oa], r[k][orr]) for k in ("frame", "unit", "reason"))
print(f"A's window {w + 1} equals the run's: {same} ({a['frame'].size} and {r['frame'].size} fits)")
