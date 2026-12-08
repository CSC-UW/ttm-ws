import numpy as np
import pandas as pd
import pytest
import spikeinterface as si
from ttm import periodic as pr

FS = 30000.0
DURATION_S = 1200.0
SIGNALS = [pr.PeriodicSignal("clock100", period_samples=300), pr.PeriodicSignal("bursts20", freq_hz=(20.04, 20.09))]


def _trains(rng):
    n = int(DURATION_S * FS)
    cycles = np.arange(0, n - 300, 300)
    clock = np.sort(cycles[rng.random(cycles.size) < 0.3] + 12)
    f = np.linspace(20.05, 20.07, int(DURATION_S * 20.06))
    t = np.cumsum(1 / f)
    bursts = np.sort((t[rng.random(t.size) < 0.7] * FS).astype(np.int64))
    poisson = np.sort(rng.integers(0, n, size=int(DURATION_S * 5)))
    return {0: clock, 1: bursts[bursts < n], 2: poisson}


def test_locks_separate_clock_burst_and_random_units():
    rng = np.random.default_rng(1)
    sorting = si.NumpySorting.from_unit_dict(_trains(rng), sampling_frequency=FS)
    locks = pr.periodic_locks(sorting, SIGNALS, pr.PeriodicParams())
    assert list(locks.index) == [0, 1, 2]
    assert locks.loc[0, "lock_clock100"] > 0.99 and locks.loc[0, "control_clock100"] < 0.1
    assert locks.loc[1, "lock_bursts20"] > 0.9 and locks.loc[1, "lock_clock100"] < 0.1
    assert locks.loc[1, "control_bursts20"] < 0.15
    assert locks.loc[2, ["lock_clock100", "lock_bursts20"]].max() < 0.15
    assert locks["is_periodic"].tolist() == [True, True, False]
    assert locks.loc[0, "n_blocks"] == 4


def test_unit_without_full_block_is_nan_and_not_periodic():
    sorting = si.NumpySorting.from_unit_dict({7: np.array([10, 20, 30])}, sampling_frequency=FS)
    locks = pr.periodic_locks(sorting, SIGNALS)
    assert locks.loc[7, "n_blocks"] == 0 and np.isnan(locks.loc[7, "lock_clock100"])
    assert not locks.loc[7, "is_periodic"]


def test_signal_validation():
    with pytest.raises(ValueError, match="exactly one"):
        pr.PeriodicSignal("x")
    with pytest.raises(ValueError, match="exactly one"):
        pr.PeriodicSignal("x", period_samples=300, freq_hz=(1.0, 2.0))
    with pytest.raises(ValueError, match="low < high"):
        pr.PeriodicSignal("x", freq_hz=(2.0, 1.0))
    sig = pr.PeriodicSignal.from_manifest({"name": "b", "freqHz": [20.04, 20.09], "note": "n"})
    assert sig.freq_hz == (20.04, 20.09) and sig.period_samples is None


def test_locks_round_trip_and_reach_a_zarr_analyzer(tmp_path):
    rec, sorting = si.generate_ground_truth_recording(durations=[30.0], num_units=3, num_channels=4, seed=0)
    signals = [pr.PeriodicSignal("clock100", period_samples=300)]
    params = pr.PeriodicParams(block_s=10.0, min_spikes=5)
    locks = pr.periodic_locks(sorting, signals, params)
    locks.loc[locks.index[1], "is_periodic"] = True
    pr.write_locks(tmp_path, locks, signals, params, sorting="s")
    assert [str(u) for u in pr.read_periodic_units(tmp_path)] == [str(locks.index[1])]
    assert pr.read_periodic_units(tmp_path / "none") is None
    az = si.create_sorting_analyzer(sorting, rec, format="zarr", folder=tmp_path / "a.zarr", sparse=False)
    for key, values in pr.unit_properties(locks, signals).items():
        az.set_sorting_property(key, values, save=True)
    again = si.load_sorting_analyzer(tmp_path / "a.zarr", load_extensions=False)
    assert again.get_sorting_property("is_periodic").tolist() == [False, True, False]
    np.testing.assert_allclose(again.get_sorting_property("lock_clock100"), locks["lock_clock100"].to_numpy())
