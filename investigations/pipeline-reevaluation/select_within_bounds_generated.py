"""circus-omp's selection threshold on generated Neuropixels data.

The data are those of the benchmark in the discussion of SpikeInterface PR #4950: the static recording of
generate_drifting_recording with its defaults (250 units, Neuropixels1-128, rates 2 to 8 Hz, noise 6 to 8 uV with a
25 um spatial decay), 100 s. The templates are the ground-truth templates averaged from the recording (2 ms before,
3 ms after, as benchmark/tests/common_benchmark_testing.py does) on the channels within 100 um of each template's
extremum. circus-omp runs with its defaults (amplitudes [0.6, inf]) in 1 s chunks, on the recording and on its noise
alone (the generator's parent recording: the same noise without the spikes), with the selections given
(--selections, default the first four):

- stock: the pin's circus-omp, which selects where the best template's amplitude estimate is over 0.25;
- within_bounds: the pin's ``select_within_bounds=True``, over the larger of 0.25 and the lower bound;
- unblocked: stock with atoms under 0.25 left out of the peak search (omp_masked.py);
- masked: within_bounds with atoms under the threshold left out of the peak search (omp_masked.py);
- release, release_unblocked: stock and unblocked on circus-omp as released in 0.105.4, without LocOMP
  (omp_release.py).

The output on the recording is scored with compare_sorter_to_ground_truth (exhaustive, match_score 0.5); unit means
are also given over the units whose template's peak is at least 5 times the noise level (snr5) and the rest. The
amplitude of each found spike that matches a ground-truth spike is compared with the size the generator gave that
spike (1 unless --amplitude-std is set), over each selection's matches and over the ground-truth spikes that all the
selections run match (common). The fits on the noise are counted for all templates and for the snr5 templates.

Needs spikeinterface with select_within_bounds: the fork branch circus-omp-duplicate-atoms-0.105.4 at 05ac652df,
which also has PR #4950's LocOMP. The saved recordings (3 GB per seed and amplitude setting) go to DATA_DIR. Run
with this directory on PYTHONPATH, for the worker processes to import omp_masked and omp_release.

Usage: select_within_bounds_generated.py DATA_DIR OUT_CSV --seeds 0 1 2 [--amplitude-std 0.1] [--n-jobs 32]
    [--selections stock within_bounds unblocked masked]
"""
import argparse
import csv
import pickle
import time
from pathlib import Path

import numpy as np
from spikeinterface.comparison import compare_sorter_to_ground_truth
from spikeinterface.core import NumpySorting, Templates, compute_sparsity, get_noise_levels, load, ms_to_samples
from spikeinterface.core.base import minimum_spike_dtype
from spikeinterface.core.waveform_tools import estimate_templates
from spikeinterface.generation import generate_drifting_recording
from spikeinterface.sortingcomponents.matching import find_spikes_from_templates

import omp_masked
import omp_release

ap = argparse.ArgumentParser()
ap.add_argument("data_dir", type=Path)
ap.add_argument("out_csv", type=Path)
ap.add_argument("--seeds", type=int, nargs="+", default=[0, 1, 2])
ap.add_argument("--amplitude-std", type=float, default=None)
ap.add_argument("--duration", type=float, default=100.0)
ap.add_argument("--n-jobs", type=int, default=32)
ap.add_argument("--selections", nargs="+", default=["stock", "within_bounds", "unblocked", "masked"])
args = ap.parse_args()
job = dict(n_jobs=args.n_jobs, chunk_duration="1s", progress_bar=False)
omp_masked.register()
omp_release.register()
SELECTIONS = {"stock": ("circus-omp", dict(select_within_bounds=False)),
              "within_bounds": ("circus-omp", dict(select_within_bounds=True)),
              "unblocked": ("circus-omp-unblocked", dict(select_within_bounds=False)),
              "masked": ("circus-omp-masked", dict(select_within_bounds=True)),
              "release": ("circus-omp-release", {}), "release_unblocked": ("circus-omp-release-unblocked", {})}


def make_data(seed: int, folder: Path) -> None:
    static, _, gt = generate_drifting_recording(num_units=250, duration=args.duration, seed=seed,
                                                amplitude_std=args.amplitude_std)
    rec = static.save(folder=folder / "rec", format="binary", overwrite=True, **job)
    static._kwargs["parent_recording"].save(folder=folder / "noise", format="binary", overwrite=True, **job)
    factor = static._kwargs["amplitude_factor"]
    gt = NumpySorting.from_sorting(gt)
    spikes = gt.to_spike_vector()
    fs = rec.sampling_frequency
    nbefore, nafter = ms_to_samples(2.0, fs), ms_to_samples(3.0, fs)
    arr = estimate_templates(rec, spikes, gt.unit_ids, nbefore, nafter, return_in_uV=False, **job)
    dense = Templates(templates_array=arr, sampling_frequency=fs, nbefore=nbefore, channel_ids=rec.channel_ids,
                      unit_ids=gt.unit_ids, probe=rec.get_probe(), is_in_uV=False)
    noise = get_noise_levels(rec, return_in_uV=False, random_slices_kwargs=dict(seed=seed), **job)
    sparsity = compute_sparsity(dense, method="radius", radius_um=100.0, peak_sign="neg", amplitude_mode="extremum")
    snr = (np.abs(arr).max(axis=1) / noise[None, :]).max(axis=1)
    with open(folder / "gt.pkl", "wb") as f:
        pickle.dump(dict(spikes=spikes, unit_ids=gt.unit_ids, fs=fs, templates=dense.to_sparse(sparsity).to_dict(),
                         snr=snr, factor=np.ones(spikes.size) if factor is None else np.asarray(factor)), f)


def score(d: dict, found: np.ndarray, templates: Templates) -> tuple[dict, np.ndarray]:
    gt = NumpySorting(d["spikes"], d["fs"], d["unit_ids"])
    s = np.zeros(found.size, dtype=minimum_spike_dtype)
    s["sample_index"], s["unit_index"] = found["sample_index"], found["cluster_index"]
    comp = compare_sorter_to_ground_truth(gt, NumpySorting(s, d["fs"], templates.unit_ids), exhaustive_gt=True,
                                          match_score=0.5)
    perf = comp.get_performance()
    gt_unit = d["spikes"]["unit_index"]
    ratio = np.full(d["spikes"].size, np.nan)
    unit_ids = list(templates.unit_ids)
    for i, u in enumerate(d["unit_ids"]):
        lab = np.asarray(comp.get_labels1(u)[0]) == "TP"
        v = comp.hungarian_match_12[u]
        if v == -1 or not lab.any():
            continue
        mine = found[found["cluster_index"] == unit_ids.index(v)]
        mine = mine[np.argsort(mine["sample_index"])]
        gi = np.flatnonzero(gt_unit == i)[lab]
        t = d["spikes"]["sample_index"][gi]
        j = np.clip(np.searchsorted(mine["sample_index"], t), 1, len(mine) - 1)
        j = np.where(np.abs(mine["sample_index"][j - 1] - t) <= np.abs(mine["sample_index"][j] - t), j - 1, j)
        ratio[gi] = mine["amplitude"][j] / d["factor"][gi]
    hi = d["snr"] >= 5
    out = dict(gt_spikes=int(d["spikes"].size), recall_all_spikes=float(np.isfinite(ratio).mean()))
    for name, m in (("", np.ones_like(hi)), ("_snr5", hi), ("_snr_lt5", ~hi)):
        for k in ("accuracy", "recall", "precision"):
            out[f"mean_{k}{name}"] = float(perf[k][m].mean())
    out.update(units_snr5=int(hi.sum()), units_accuracy_zero=int((perf["accuracy"] == 0).sum()))
    err = np.abs(ratio[np.isfinite(ratio)] - 1)
    out.update(amp_err_median=float(np.median(err)), amp_err_p90=float(np.quantile(err, 0.9)))
    return out, ratio


rows = []
for seed in args.seeds:
    tag = f"seed{seed}" + ("" if args.amplitude_std is None else f"_std{args.amplitude_std:g}")
    folder = args.data_dir / tag
    if not (folder / "gt.pkl").exists():
        make_data(seed, folder)
    with open(folder / "gt.pkl", "rb") as f:
        d = pickle.load(f)
    templates = Templates.from_dict(d["templates"])
    hi_templates = np.flatnonzero(d["snr"] >= 5)
    seed_rows, ratios = [], {}
    for traces in ("recording", "noise"):
        rec = load(folder / ("rec" if traces == "recording" else "noise"))
        for selection in args.selections:
            method, kwargs = SELECTIONS[selection]
            t0 = time.perf_counter()
            found = find_spikes_from_templates(rec, templates, method=method, method_kwargs=kwargs, job_kwargs=job)
            row = dict(seed=seed, amplitude_std=args.amplitude_std, traces=traces, selection=selection,
                       secs=time.perf_counter() - t0, fits=int(found.size),
                       fits_snr5=int(np.isin(found["cluster_index"], hi_templates).sum()))
            if traces == "recording":
                sc, ratios[selection] = score(d, found, templates)
                row.update(sc)
            print({k: (round(v, 4) if isinstance(v, float) else v) for k, v in row.items()}, flush=True)
            seed_rows.append(row)
    common = np.all([np.isfinite(r) for r in ratios.values()], axis=0)
    for row in seed_rows:
        if row["traces"] == "recording":
            err = np.abs(ratios[row["selection"]][common] - 1)
            row.update(common_spikes=int(common.sum()), amp_err_common_median=float(np.median(err)),
                       amp_err_common_p90=float(np.quantile(err, 0.9)))
    rows += seed_rows

fields = list(dict.fromkeys(k for r in rows for k in r))
new = not args.out_csv.exists()
with open(args.out_csv, "a", newline="") as f:
    w = csv.DictWriter(f, fieldnames=fields)
    if new:
        w.writeheader()
    w.writerows({k: (round(v, 4) if isinstance(v, float) else v) for k, v in r.items()} for r in rows)
