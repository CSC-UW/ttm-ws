"""``ttm-sort`` with another seed sorter in place of MountainSort5 as ``ttm.tracking.sort_chunk`` runs it.

    --seed-sorter ks4        ttm.tracking.sort_chunk_ks4 with its defaults (one Kilosort 4 pass over all
                             channels, units given the tetrode of their peak channel)
    --seed-sorter ms5-t45    MountainSort5 as in production but with detect_threshold 4.5 (production 5.5)
    --seed-sorter ms5-white  MountainSort5 as in production but without its own whitening, on the traces
                             whitened by the run's whitening.npz (the whitening the carry matches with)
    --seed-sorter ms5-wide   MountainSort5 as in production but with snippets of 30 samples before and 60 after
                             the peak (the template's span; production 20 and 20) and 6 PCA components per
                             channel (production 3)
    --seed-sorter tdc2       Tridesclous2 per tetrode, its defaults but apply_preprocessing=False
    --seed-sorter lupin      Lupin per tetrode, its defaults but apply_preprocessing=False

The seed bank, its snr and spike-count floors and the merge at cosine 0.95 are ttm-sort's own. Re-seeds use
the same sorter. Other arguments go to ttm-sort unchanged.
    ~/projects/ttm-ws/.venv/bin/python seed_sort.py seed --seed-sorter ks4 --subject S --experiment E --run R ...
"""
import argparse
import sys

import numpy as np

from ttm import tracking
from ttm.cli import sort
from ttm.cli._common import add_experiment_args, experiment_from_args

CHOICES = ("ks4", "ms5-t45", "ms5-white", "ms5-wide", "tdc2", "lupin")


def patch(kind, run_dir):
    orig = tracking.sort_chunk

    if kind == "ks4":
        def sort_chunk(chunk_binary, out_dir, **kw):
            return tracking.sort_chunk_ks4(chunk_binary, out_dir)
    elif kind == "ms5-t45":
        def sort_chunk(chunk_binary, out_dir, **kw):
            return orig(chunk_binary, out_dir, **dict(kw, detect_threshold=4.5))
    elif kind == "ms5-white":
        def sort_chunk(chunk_binary, out_dir, *, whitening_seed=42, detect_threshold=5.5, detect_sign=-1,
                       scheme2_training_duration_sec=None, sort_n_jobs=5):
            import pathlib

            import spikeinterface.sorters as ss
            from ttm.carry import whitened_recording

            rec = whitened_recording(chunk_binary, np.load(run_dir / "whitening.npz")["W"])
            if scheme2_training_duration_sec is None:
                scheme2_training_duration_sec = rec.get_num_frames() / rec.get_sampling_frequency()
            return ss.run_sorter_by_property(
                "mountainsort5", rec, grouping_property="group", folder=str(pathlib.Path(out_dir) / "by_group"),
                engine="joblib", engine_kwargs={"n_jobs": sort_n_jobs}, verbose=False, scheme="2", filter=False,
                whiten=False, whitening_seed=whitening_seed,
                scheme2_training_duration_sec=float(scheme2_training_duration_sec),
                scheme2_training_recording_sampling_mode="uniform", detect_threshold=detect_threshold,
                detect_sign=detect_sign)
    elif kind == "ms5-wide":
        def sort_chunk(chunk_binary, out_dir, **kw):
            import pathlib

            import spikeinterface.sorters as ss

            dur = chunk_binary.get_num_frames() / chunk_binary.get_sampling_frequency()
            return ss.run_sorter_by_property(
                "mountainsort5", chunk_binary, grouping_property="group",
                folder=str(pathlib.Path(out_dir) / "by_group"), engine="joblib", engine_kwargs={"n_jobs": 5},
                verbose=False, scheme="2", filter=False, whiten=True, whitening_seed=kw.get("whitening_seed", 42),
                scheme2_training_duration_sec=float(dur), scheme2_training_recording_sampling_mode="uniform",
                detect_threshold=kw.get("detect_threshold", 5.5), detect_sign=-1, snippet_T1=30, snippet_T2=60,
                npca_per_channel=6)
    elif kind in ("tdc2", "lupin"):
        def sort_chunk(chunk_binary, out_dir, **kw):
            import pathlib

            import spikeinterface.sorters as ss

            name = {"tdc2": "tridesclous2", "lupin": "lupin"}[kind]
            return ss.run_sorter_by_property(
                name, chunk_binary, grouping_property="group", folder=str(pathlib.Path(out_dir) / "by_group"),
                engine="joblib", engine_kwargs={"n_jobs": 8}, verbose=False, apply_preprocessing=False,
                seed=kw.get("whitening_seed", 42), job_kwargs={"n_jobs": 1})
    else:
        raise ValueError(kind)
    tracking.sort_chunk = sort_chunk


def main(argv=None) -> None:
    argv = list(sys.argv[1:] if argv is None else argv)
    ap = argparse.ArgumentParser(add_help=False)
    add_experiment_args(ap)
    ap.add_argument("--run", default="main")
    ap.add_argument("--seed-sorter", required=True, choices=CHOICES)
    a, _ = ap.parse_known_args(argv)
    i = argv.index("--seed-sorter")
    del argv[i : i + 2]
    run_dir = experiment_from_args(a).sorting_dir(a.run, subdir="sortings_carry")
    patch(a.seed_sorter, run_dir)
    print(f"seed sorter: {a.seed_sorter}", flush=True)
    sort.main(argv)


if __name__ == "__main__":
    main()
