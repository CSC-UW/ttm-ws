"""Choose the hybrid's donor units and where each goes; writes donors.csv.

Candidates: units of the TTM-003-48H and TTM-003-48H-2 main sorts that are not multi-unit, with presence
ratio at least 0.99, on tetrodes 3 to 11 (groups), with L-ratio at most 0.6 and isolation distance at least
24 (the analyzer stage's all-spike PC metrics).

Targets on TTM-003-SD1: dev 2, 15, 9, 7; held out 12, 1, 10, 4. Groups 2 and 12 each get a look-alike pair
(the negative control): of the pairs of candidates from different tetrode numbers, the one whose templates,
with the second's wires permuted to fit the first best, have the highest shift-cosine under the seed's merge
threshold (CarryParams.seed_dedup_cos, 0.95, by the function the seed's merge uses) (dev pair first, then the
held-out pair from what is left). A pair at or over the threshold would be merged by the seed by design. Every other target gets one candidate with SNR under the candidates' median and one at or
above it, drawn at random, never from the target's own tetrode number and never two from one tetrode
number. Each target channel j receives donor channel perm[j] of the donor tetrode (store order); the
permutation is random, except that the second unit of a pair follows the first.
~/projects/ttm-ws/.venv/bin/python donors.py"""
import itertools
import sys

sys.dont_write_bytecode = True

import numpy as np
import pandas as pd

import hyb

SEED = 20261122
MERGE_COS = 0.95
DEV = {"control": [2], "regular": [15, 9, 7]}
HELD = {"control": [12], "regular": [1, 10, 4]}


def candidates():
    import spikeinterface as si

    rows, temps = [], {}
    for exp in hyb.DONORS:
        an = si.load_sorting_analyzer(f"{hyb.main_run(exp)}/analyzer.zarr", load_extensions=False)
        an.load_extension("quality_metrics")
        an.load_extension("templates")
        qm = an.get_extension("quality_metrics").get_data()
        T = an.get_extension("templates").get_data(operator="average")
        store = si.read_zarr(hyb.store_path(exp)).remove_channels(hyb.dropped(exp))
        assert list(store.channel_ids) == list(an.channel_ids)
        cg = np.asarray(store.get_property("group")).astype(int)
        grp = np.asarray(an.sorting.get_property("group")).astype(int)
        mua = np.asarray(an.sorting.get_property("is_mua")).astype(bool)
        for i, u in enumerate(an.unit_ids):
            q = qm.loc[u]
            ok = (not mua[i] and q.presence_ratio >= 0.99 and 3 <= grp[i] <= 11 and q.l_ratio <= 0.6
                  and q.isolation_distance >= 24)
            if not ok:
                continue
            ch = np.flatnonzero(cg == grp[i])
            assert len(ch) == 4
            temps[(exp, int(u))] = T[i][:, ch]
            rows.append(dict(session=exp, unit=int(u), group=int(grp[i]), snr=float(q.snr),
                             firing_rate=float(q.firing_rate), amplitude_median=float(q.amplitude_median),
                             l_ratio=float(q.l_ratio), isolation_distance=float(q.isolation_distance),
                             num_spikes=int(q.num_spikes)))
    return pd.DataFrame(rows), temps


def best_perm(a, b):
    """The permutation p of b's channels (b[:, p[k]] beside a[:, k]) with the highest shift-cosine, and that
    cosine."""
    from ttm.tracking import cosine_from_templates

    best = (-2.0, None)
    for p in itertools.permutations(range(4)):
        c = cosine_from_templates(a, b[:, list(p)], max_shift_samples=10)
        if c > best[0]:
            best = (c, np.array(p))
    return best[1], best[0]


def main():
    c, temps = candidates()
    print(c.round(3).to_string())
    rng = np.random.default_rng(SEED)
    key = list(zip(c.session, c.unit))
    used, out = set(), []
    med = float(c.snr.median())

    def row(i, split, role, target, perm, cos=np.nan, partner=""):
        r = c.iloc[i].to_dict()
        r.update(split=split, role=role, target_group=target, perm=" ".join(map(str, perm)), pair_cosine=cos,
                 partner=partner)
        used.add(i)
        out.append(r)

    for split, plan in (("dev", DEV), ("held", HELD)):
        for target in plan["control"]:
            best = (-2.0, None)
            for i, j in itertools.combinations(range(len(c)), 2):
                if i in used or j in used or c.group[i] == c.group[j]:
                    continue
                p, cos = best_perm(temps[key[i]], temps[key[j]])
                if MERGE_COS > cos > best[0]:
                    best = (cos, (i, j, p))
            cos, (i, j, p) = best
            pa = rng.permutation(4)
            na, nb = (f"{c.session[k]}:{c.unit[k]}" for k in (i, j))
            row(i, split, "control", target, pa, cos, nb)
            row(j, split, "control", target, p[pa], cos, na)
        for target in plan["regular"]:
            picked = []
            for small in (True, False):
                pool = [k for k in range(len(c)) if k not in used and c.group[k] != target
                        and (c.snr[k] < med) == small and c.group[k] not in [c.group[q] for q in picked]]
                k = int(rng.choice(pool))
                picked.append(k)
                row(k, split, "small" if small else "large", target, rng.permutation(4))
    d = pd.DataFrame(out)
    d.insert(0, "name", [f"d{k:02d}" for k in range(len(d))])
    d.to_csv(f"{hyb.HERE}/donors.csv", index=False)
    print(f"\nSNR median of candidates {med:.2f}")
    print(d.round(3).to_string())


if __name__ == "__main__":
    main()
