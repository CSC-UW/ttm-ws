import numpy as np
import pytest
import spikeinterface as si

from ttm.emg import emg_channels


def _rec():
    rec = si.generate_recording(num_channels=8, durations=[1.0], seed=0)
    rec.set_property("tetrode", np.repeat(["TT1", "TT2"], 4))
    rec = rec.rename_channels([f"CH{i}" for i in range(1, 9)])
    return rec


def test_emg_channels_take_each_tetrodes_first_good_channel() -> None:
    rec = _rec()
    assert emg_channels(rec, ["TT1", "TT2"]).tolist() == [0, 4]
    assert emg_channels(rec, ["TT2", "TT1"], bad_channels=["CH5", "CH6"]).tolist() == [6, 0]


def test_emg_channels_refuse_a_tetrode_without_good_channels() -> None:
    rec = _rec()
    with pytest.raises(ValueError, match="TT2"):
        emg_channels(rec, ["TT1", "TT2"], bad_channels=["CH5", "CH6", "CH7", "CH8"])
    with pytest.raises(ValueError, match="TT3"):
        emg_channels(rec, ["TT3"])
    with pytest.raises(ValueError, match="no EMG tetrodes"):
        emg_channels(rec, [])
