"""Seed stage outcomes of several ttm-sort runs on the same first window, tetrode by tetrode: each run's
MountainSort5 clusters matched to a reference run's by shift-cosine of their plain templates, the
pairs of clusters on a tetrode at or above the seed merge's cosine, and the units in each seed bank,
so that the seed decisions a changed binary makes can be set against those of replicates
(dither_binary.py copies, which can be of the first window only). Templates are drawn over all of a
run's clusters, as ttm.carry.dedup_units draws them, so the pair cosines are the seed merge's own
wherever every cluster passed its snr and spike filters.
~/projects/ttm-ws/.venv/bin/python seed_replicates.py OUT_PREFIX REF_RUN_DIR RUN_DIR [RUN_DIR ...]
    [--groups 3 4 5 6 7 8 9 10 11] [--near 0.93]
Writes OUT_PREFIX_clusters.csv (a run's clusters with their best reference match) and
OUT_PREFIX_pairs.csv (pairs of a run's clusters on a tetrode with shift-cosine NEAR or more)."""
import argparse
import ast
import dataclasses
import json
import pathlib

import numpy as np
import pandas as pd
import ttm.carry as cr
from ttm.tracking import cosine_from_templates


def seed_clusters(run_dir: pathlib.Path, groups: list[int]):
    info = json.loads((run_dir / "carry_params.json").read_text())
    known = {f.name for f in dataclasses.fields(cr.CarryParams)}
    P = cr.CarryParams(**{k: v for k, v in info["params"].items() if k in known})
    drop = info["inputs"].get("dropped_channels", [])
    rec = cr.open_sorting_recording(info["inputs"]["binary"], ast.literal_eval(drop) if isinstance(drop, str) else drop)
    fs = rec.get_sampling_frequency()
    win0 = rec.frame_slice(0, min(int(P.window_s * fs), rec.get_num_frames()))
    win0.reset_times()
    ref0 = cr.sort_window(win0, run_dir / "seed_sort", P)
    sel = ref0
    dense, _ = cr.unit_templates(sel, win0, n_jobs=16, with_snr=False, seed=P.template_seed)
    rg = np.asarray(win0.get_property("group")).astype(int)
    sg = np.asarray(sel.get_property("group")).astype(int)
    out = {}
    for g in groups:
        idx = np.flatnonzero(sg == g)
        out[g] = {"ids": [int(sel.unit_ids[i]) for i in idx],
                  "spikes": [len(sel.get_unit_spike_train(sel.unit_ids[i])) for i in idx],
                  "T": [dense[i][:, rg == g] for i in idx]}
    bank = np.load(run_dir / "bank0.npz")
    return out, P, {g: int((bank["group"] == g).sum()) for g in groups}


def main(a):
    runs = [pathlib.Path(r) for r in [a.ref] + a.runs]
    ref = None
    crow, prow = [], []
    for k, run in enumerate(runs):
        cl, P, nbank = seed_clusters(run, a.groups)
        if k == 0:
            ref = cl
        for g in a.groups:
            c, rc = cl[g], ref[g]
            shift = P.max_shift_samples
            M = np.array([[cosine_from_templates(t, r, max_shift_samples=shift) for r in rc["T"]] for t in c["T"]])
            for i, cid in enumerate(c["ids"]):
                j = int(np.argmax(M[i])) if M.size else -1
                crow.append({"run": run.name, "group": g, "cluster": cid, "spikes": c["spikes"][i],
                             "ref_cluster": rc["ids"][j] if j >= 0 else np.nan,
                             "ref_spikes": rc["spikes"][j] if j >= 0 else np.nan,
                             "ref_cos": float(M[i, j]) if j >= 0 else np.nan,
                             "bank_units": nbank[g], "clusters": len(c["ids"])})
            for i in range(len(c["ids"])):
                for j in range(i + 1, len(c["ids"])):
                    cs = cosine_from_templates(c["T"][i], c["T"][j], max_shift_samples=shift)
                    if cs >= a.near:
                        ri = rc["ids"][int(np.argmax(M[i]))] if M.size else np.nan
                        rj = rc["ids"][int(np.argmax(M[j]))] if M.size else np.nan
                        prow.append({"run": run.name, "group": g, "a": c["ids"][i], "b": c["ids"][j],
                                     "ref_a": ri, "ref_b": rj, "cos": cs, "merged": cs >= P.seed_dedup_cos})
        print(f"{run.name}: done", flush=True)
    C, Pp = pd.DataFrame(crow), pd.DataFrame(prow)
    C.round(4).to_csv(f"{a.out}_clusters.csv", index=False)
    Pp.round(4).to_csv(f"{a.out}_pairs.csv", index=False)
    pd.set_option("display.width", 250)
    print(C.pivot_table(index="group", columns="run", values="clusters", aggfunc="first")[[r.name for r in runs]])
    print(C.pivot_table(index="group", columns="run", values="bank_units", aggfunc="first")[[r.name for r in runs]])
    if len(Pp):
        Pp["pair"] = Pp.ref_a.astype(int).astype(str) + "/" + Pp.ref_b.astype(int).astype(str)
        print(Pp.pivot_table(index=["group", "pair"], columns="run", values="cos", aggfunc="max")
              .reindex(columns=[r.name for r in runs]).round(3).to_string())


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("out"); ap.add_argument("ref"); ap.add_argument("runs", nargs="*")
    ap.add_argument("--groups", type=int, nargs="+", default=list(range(3, 12)))
    ap.add_argument("--near", type=float, default=0.93)
    main(ap.parse_args())
