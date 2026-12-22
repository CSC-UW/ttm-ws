"""Summary of foreign_fits.py by state, bar and donor band, with the piece as the unit.

Per piece and bar:
- donor rates per template-second (donor templates present on TT4 to TT12 in that piece): accepted,
  new (no fit the bank alone accepted within 5 samples on the tetrode), held, and snr_only;
- per band, the donors' new fits per template-second;
- the bank's fits per unit-second with the bank alone, its added fits (accepted at the table's bar
  with no fit accepted at the run's bar on the tetrode within 5 samples), its dropped fits (the
  converse), and its loss to the donors (accepted with the bank alone minus accepted with them);
- the median over the bank's units and over the donors of the bar in the piece's own noise.
Per state, the median over its pieces with the 25th and 75th percentiles, and the min and max.
Then the snr of the donors' new fits and of the bank's added fits, pooled by state and bar, in bins.

Usage: foreign_summary.py PIECES.csv OUT_PREFIX RESULTS_PREFIX
Pieces are told apart by their span (one window may hold two). Reads OUT_PREFIX.csv and
OUT_PREFIX_times.npz; writes RESULTS_PREFIX_pieces.csv,
RESULTS_PREFIX_states.csv and RESULTS_PREFIX_snr.csv.
"""
import sys

import numpy as np
import pandas as pd

MATCH = 5
FS = 30000.0
SNR_BINS = [4.5, 5.0, 5.5, 6.0, 7.0, 8.0, np.inf]


def near(t, other):
    if other.size == 0 or t.size == 0:
        return np.zeros(t.size, bool)
    j = np.searchsorted(other, t)
    lo = np.abs(t - other[np.clip(j - 1, 0, other.size - 1)])
    hi = np.abs(other[np.clip(j, 0, other.size - 1)] - t)
    return np.minimum(lo, hi) <= MATCH


def main():
    pieces_in, src, dst = sys.argv[1], sys.argv[2], sys.argv[3]
    pc = pd.read_csv(pieces_in).reset_index(names="piece")
    d = pd.read_csv(f"{src}.csv").merge(pc[["window", "offset_s", "piece"]], on=["window", "offset_s"])
    z = np.load(f"{src}_times.npz")
    t = pd.DataFrame({c: z[c] for c in z.files})
    start = np.round(pc.start_s.to_numpy() * FS).astype(np.int64)
    order = np.argsort(start)
    s_sorted, idx = start[order], pc.piece.to_numpy()[order]
    i = np.searchsorted(s_sorted, t.frame.to_numpy(), side="right") - 1
    t["piece"] = idx[i]
    kind = pc.set_index("piece")["kind"]
    window = pc.set_index("piece")["window"]

    added, dropped = [], []
    for (w, tt), g in t[t.run == "bank"].groupby(["piece", "tetrode"]):
        tm, tb = g[g.bar == "main"], g[g.bar == "table"]
        added.append(tb[~near(tb.frame.to_numpy(), np.sort(tm.frame.to_numpy()))])
        dropped.append(tm[~near(tm.frame.to_numpy(), np.sort(tb.frame.to_numpy()))])
    added, dropped = pd.concat(added), pd.concat(dropped)

    rows = []
    for (w, bar), g in d.groupby(["piece", "bar"]):
        sec = float(g.seconds.iloc[0])
        bank = g[(g.run == "bank")]
        own_f = g[(g.run == "foreign") & (g.unit >= 0)]
        don = g[(g.run == "foreign") & (g.unit < 0)]
        n_units, n_don = len(bank), len(don)
        r = dict(piece=w, window=window[w], kind=kind[w], bar=bar, units=n_units, donors=n_don,
                 bank_per_unit_s=bank.accepted.sum() / (n_units * sec),
                 bank_loss_per_unit_s=(bank.accepted.sum() - own_f.accepted.sum()) / (n_units * sec),
                 donor_accepted=don.accepted.sum() / (n_don * sec) if n_don else np.nan,
                 donor_new=don.new.sum() / (n_don * sec) if n_don else np.nan,
                 donor_held=don.held.sum() / (n_don * sec) if n_don else np.nan,
                 donor_snr_only=don.snr_only.sum() / (n_don * sec) if n_don else np.nan,
                 bar_units=bank.bar_in_piece_noise.median(), bar_donors=don.bar_in_piece_noise.median())
        for b in range(3):
            db = don[don.band == b]
            r[f"donor_new_band{b}"] = db.new.sum() / (len(db) * sec) if len(db) else np.nan
        if bar == "table":
            r["bank_added_per_unit_s"] = int((added.piece == w).sum()) / (n_units * sec)
            r["bank_dropped_per_unit_s"] = int((dropped.piece == w).sum()) / (n_units * sec)
        rows.append(r)
    pieces = pd.DataFrame(rows).sort_values(["kind", "bar", "window"])
    pieces.to_csv(f"{dst}_pieces.csv", index=False)

    cols = [c for c in pieces.columns if c not in ("piece", "window", "kind", "bar", "units", "donors")]
    st = []
    for (k, bar), g in pieces.groupby(["kind", "bar"]):
        for c in cols:
            v = g[c].dropna()
            if v.empty:
                continue
            st.append(dict(kind=k, bar=bar, measure=c, pieces=len(v), median=v.median(), q25=v.quantile(0.25),
                           q75=v.quantile(0.75), min=v.min(), max=v.max(), mean=v.mean()))
    pd.DataFrame(st).to_csv(f"{dst}_states.csv", index=False)

    snr = []
    new = t[(t.run == "foreign") & (t.unit < 0) & ~t.held.astype(bool)]
    for name, s in (("donor_new", new), ("bank_added", added.assign(bar="table"))):
        for (w_kind, bar), g in s.assign(kind=s.piece.map(kind)).groupby(["kind", "bar"]):
            h = np.histogram(g.snr, SNR_BINS)[0]
            snr += [dict(set=name, kind=w_kind, bar=bar, lo=lo, hi=hi, fits=int(n), share=n / max(h.sum(), 1))
                    for lo, hi, n in zip(SNR_BINS[:-1], SNR_BINS[1:], h)]
    pd.DataFrame(snr).to_csv(f"{dst}_snr.csv", index=False)


if __name__ == "__main__":
    main()
