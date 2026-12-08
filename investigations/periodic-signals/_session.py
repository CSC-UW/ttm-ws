"""A TTM-003 experiment's store, its recording without the manifest's bad channels, `main`'s
preprocessing of it, and its periodic signals, as ttm-sort's binary stage builds them."""
import pathlib

import numpy as np
import spikeinterface as si
from ttm.periodic import PeriodicSignal
from ttm.sorting import bad_channel_ids, preprocess_for_sorting
from ttm.subject import Experiment, Subject

ROOT = pathlib.Path(__file__).resolve().parents[2]


def session(name):
    subj = Subject.from_toml(ROOT / "subjects/ttm-003/subject.toml")
    exp = Experiment.from_toml(ROOT / f"subjects/ttm-003/experiments/{name}.toml", subject=subj)
    store = si.read_zarr(str(exp.store_path()))
    store.reset_times()
    drop = bad_channel_ids(store, exp.badChannels, exp.badTetrodes)
    raw = store.remove_channels(drop) if drop else store
    run = exp.sorting_dir("main", subdir="sortings_carry")
    pp = preprocess_for_sorting(raw, wire_timing=dict(np.load(run / "wire_timing.npz")), freq_max=6000.0)
    signals = [PeriodicSignal.from_manifest(e) for e in exp.periodicSignals]
    return exp, raw, pp, signals
