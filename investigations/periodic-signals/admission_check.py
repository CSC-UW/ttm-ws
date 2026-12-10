"""Where two carries of one recording's binaries differ in which fits they accept on one tetrode.

Usage: ~/projects/ttm-ws/.venv/bin/python admission_check.py RUN_A RUN_B TETRODE [FIRST-LAST]

RUN_A and RUN_B are run directories with carry/spikes_wNN.npz and carry/bankin_wNN.npz, TETRODE is e.g.
TT9 (bank group 8), and the windows are FIRST to LAST (default 0-11). A spike of one run is in the other
if the other has a spike on the tetrode within 5 samples. Prints, for B's accepted spikes with no accepted
spike of A, how many A fitted and A's reasons for rejecting them, and their snr and cos_pl in each run; for
spikes both accept, B's snr and cos_pl minus A's; and the share of A's accepted spikes with cos_pl under
0.55, 0.05 above the shape floor.
"""
import sys

import numpy as np

REASONS = {0: "accepted", 1: "snr or relative floor", 2: "shape", 3: "refractory", 5: "bad period"}
TOL = 5


def nearest(a, b):
    i = np.searchsorted(b, a)
    i0, i1 = np.clip(i - 1, 0, len(b) - 1), np.clip(i, 0, len(b) - 1)
    d0, d1 = np.abs(a - b[i0]), np.abs(a - b[i1])
    return np.where(d0 <= d1, i0, i1), np.minimum(d0, d1)


def tetrode_fits(run, w, group):
    z = np.load(f"{run}/carry/spikes_w{w:02d}.npz")
    b = np.load(f"{run}/carry/bankin_w{w:02d}.npz")
    sel = np.isin(z["unit"], b["ids"][b["group"] == group])
    o = np.argsort(z["frame"][sel], kind="stable")
    return {k: z[k][sel][o] for k in ("frame", "snr", "cos_pl", "reason")}


def q(x):
    return np.round(np.percentile(x, [10, 25, 50, 75, 90]), 3)


def main():
    run_a, run_b, tet = sys.argv[1:4]
    first, last = map(int, (sys.argv[4] if len(sys.argv) > 4 else "0-11").split("-"))
    group = int(tet[2:]) - 1
    n_a = n_b = 0
    reasons = np.zeros(8, np.int64)
    extra_b, unfit = 0, 0
    snr_b, snr_a, cos_b, cos_a, snr_kept = [], [], [], [], []
    d_snr, d_cos, cos_acc_a = [], [], []
    for w in range(first, last + 1):
        A, B = tetrode_fits(run_a, w, group), tetrode_fits(run_b, w, group)
        aa, ba = A["reason"] == 0, B["reason"] == 0
        n_a, n_b = n_a + aa.sum(), n_b + ba.sum()
        fb = {k: v[ba] for k, v in B.items()}
        fa = {k: v[aa] for k, v in A.items()}
        cos_acc_a.append(fa["cos_pl"])
        j, d = nearest(fb["frame"], fa["frame"])
        both = d <= TOL
        d_snr.append(fb["snr"][both] - fa["snr"][j[both]])
        d_cos.append(fb["cos_pl"][both] - fa["cos_pl"][j[both]])
        snr_kept.append(fb["snr"][both])
        new = ~both
        extra_b += new.sum()
        k, dk = nearest(fb["frame"][new], A["frame"])
        fit = dk <= TOL
        unfit += (~fit).sum()
        reasons += np.bincount(A["reason"][k[fit]], minlength=8)[:8]
        snr_b.append(fb["snr"][new][fit])
        cos_b.append(fb["cos_pl"][new][fit])
        snr_a.append(A["snr"][k[fit]])
        cos_a.append(A["cos_pl"][k[fit]])
    cat = np.concatenate
    print(f"{tet}, windows {first} to {last}: A accepted {n_a:,}, B accepted {n_b:,}")
    print(f"B's accepted with no accepted spike of A: {extra_b:,}; A fitted none of them for {unfit:,}")
    print("A's reasons for the rest: " + ", ".join(f"{REASONS[r]} {reasons[r]:,}" for r in REASONS if r))
    print(f"their snr in B {q(cat(snr_b))}, in A {q(cat(snr_a))} (percentiles 10, 25, 50, 75, 90)")
    print(f"their cos_pl in B {q(cat(cos_b))}, in A {q(cat(cos_a))}")
    print(f"B's spikes accepted by both: snr {q(cat(snr_kept))}")
    print(f"spikes accepted by both ({cat(d_cos).size:,}): B minus A snr {q(cat(d_snr))}, cos_pl {q(cat(d_cos))}")
    print(f"share of A's accepted with cos_pl under 0.55: {np.mean(cat(cos_acc_a) < 0.55):.3f}")


if __name__ == "__main__":
    main()
