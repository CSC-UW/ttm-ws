"""A carry that stops matching a unit which accepts almost nothing, until a probe window.

``register(N, K, M)`` wraps ``ttm.carry.run_carry`` and the ``ttm.carry.match_window`` in place (so it composes
with omp_gated.register, called first). Before matching window w, a unit of the bank is retired when, in each of
its last K windows it was matched in (spikes_wNN.npz of the carry so far), it accepted under N spikes; a retired
unit is not matched, so it keeps accepting none and stays retired until a window w with w % M == 0 (M = 0: never),
where every unit is matched. Units added by a re-seed start with no history. The retired units of each window are
written to retired.csv in the carry's directory, the units matched to matched_wNN.npy and the rule to
retire_rule.json.
"""
import json
import pathlib

import numpy as np

STATE = {}


def _history(out_dir, ids):
    """Per unit of ``ids``, the accepted counts of the windows it was matched in, oldest first."""
    hist = {int(u): [] for u in ids}
    for f in sorted(out_dir.glob("spikes_w*.npz")):
        w = int(f.stem[8:])
        b = out_dir / f"bankin_w{w:02d}.npz"
        if not b.exists():
            continue
        z = np.load(f)
        acc = z["unit"][z["reason"] == 0].astype(np.int64)
        m = out_dir / f"matched_w{w:02d}.npy"
        matched = set((np.load(m) if m.exists() else np.load(b)["ids"]).tolist())
        for u in hist:
            if u in matched:
                hist[u].append(int(np.sum(acc == u)))
    return hist


def register(N: int, K: int, M: int) -> None:
    from ttm import carry as cr

    run_carry, match_window = cr.run_carry, cr.match_window

    def wrapped_run_carry(binary, W, bank0, out_dir, **kw):
        out_dir = pathlib.Path(out_dir)
        out_dir.mkdir(parents=True, exist_ok=True)
        STATE["out_dir"] = out_dir
        (out_dir / "retire_rule.json").write_text(json.dumps({"N": N, "K": K, "M": M}))
        return run_carry(binary, W, bank0, out_dir, **kw)

    def wrapped_match_window(recording, bank, amplitudes, params, *, n_jobs):
        out_dir = STATE["out_dir"]
        done = sorted(int(f.stem[8:]) for f in out_dir.glob("spikes_w*.npz"))
        w = done[-1] + 1 if done else 0
        active = np.ones(len(bank.ids), bool)
        if not (M and w % M == 0):
            hist = _history(out_dir, bank.ids)
            for k, u in enumerate(bank.ids):
                h = hist[int(u)][-K:]
                active[k] = not (len(h) == K and max(h) < N)
        with open(out_dir / "retired.csv", "a") as fh:
            for u, g in zip(bank.ids[~active], bank.group[~active]):
                fh.write(f"{w},{int(u)},{int(g) + 1}\n")
        np.save(out_dir / f"matched_w{w:02d}.npy", bank.ids[active])
        sub = cr.Bank(bank.ids[active], bank.group[active], bank.T[active])
        sp = match_window(recording, sub, amplitudes[active], params, n_jobs=n_jobs)
        sp["cluster_index"] = np.flatnonzero(active)[sp["cluster_index"]]
        return sp

    cr.run_carry, cr.match_window = wrapped_run_carry, wrapped_match_window
