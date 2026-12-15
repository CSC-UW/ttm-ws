"""Carry the banks after a re-seed (A as run, B noise fill, C bad-period spikes dropped, D bad periods cut out; B's
and C's added ids + 1000, D's + 2000) through the windows after it, on a rebuilt binary of those windows, and check
A's first window against the run's. args: run_dir binary first_window cmp_dir [banks to carry, default ABC; "-" for
the check alone]"""
import sys, ast, re, json, pathlib, numpy as np, pandas as pd
from ttm import carry as cr
run, binary, w0, cmp = pathlib.Path(sys.argv[1]), sys.argv[2], int(sys.argv[3]), pathlib.Path(sys.argv[4])
which = sys.argv[5] if len(sys.argv) > 5 else "ABC"
params = cr.CarryParams()
info = json.loads((run / "carry_params.json").read_text())["inputs"]
W = np.load(run / "whitening.npz")["W"]
rec = cr.open_sorting_recording(binary); fs = rec.get_sampling_frequency(); n = rec.get_num_frames()
off = w0 * int(params.window_s * fs)
bad = {g: [(s - off, e - off) for s, e in iv if e > off and s < off + n] for g, iv in cr.read_bad_periods(info["bad_periods"], fs).items()}
bad = {g: [(max(0, s), min(n, e)) for s, e in iv] for g, iv in bad.items() if iv}
log = (run / "ttm-sort.log").read_text()
added = ast.literal_eval(re.search(rf"reseed after window {w0 - 1}: \+\d+ units (\[.*\])", log)[1])
bankA = cr.Bank.load(run / "carry" / f"bank_w{w0 - 1:02d}.npz")
pre = ~np.isin(bankA.ids, [u for u, _, _ in added])
bank0 = cr.Bank(bankA.ids[pre], bankA.group[pre], bankA.T[pre])
banks = {"A": bankA}
for t in "BCD":
    if t not in which:
        continue
    z = np.load(cmp / f"added_{t}.npz")
    banks[t] = cr.Bank(np.r_[bank0.ids, z["ids"] + (2000 if t == "D" else 1000)], np.r_[bank0.group, z["group"]], np.concatenate([bank0.T, z["T"]]))
nwin = int(np.ceil(n / int(params.window_s * fs)))
for t, b in banks.items():
    if t not in which:
        continue
    cr.run_carry(binary, W, b, cmp / f"carry_{t}", params=params, windows=range(nwin), bad_periods=bad,
                 reseed_dir=cmp / f"reseed_{t}", n_jobs=16, workers=8)
a = np.load(cmp / "carry_A" / "spikes_w00.npz"); r = np.load(run / "carry" / f"spikes_w{w0:02d}.npz")
oa, orr = np.lexsort((a["reason"], a["unit"], a["frame"])), np.lexsort((r["reason"], r["unit"], r["frame"]))
same = a["frame"].size == r["frame"].size and np.array_equal(a["frame"][oa] + off, r["frame"][orr]) and all(np.array_equal(a[k][oa], r[k][orr]) for k in ("unit", "reason"))
print(f"A's first window equals the run's window {w0}: {same} ({a['frame'].size} and {r['frame'].size} fits; "
      f"accepted {int((a['reason'] == 0).sum())} and {int((r['reason'] == 0).sum())})")
