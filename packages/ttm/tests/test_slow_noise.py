import dataclasses
import json

import numpy as np
import pytest

pytest.importorskip("spikeinterface.sortingcomponents")
import spikeinterface as si
from ttm import capture as cp
from ttm import carry as cr
from ttm import slow_noise as sn

FS = 30000.0
CP = dataclasses.replace(cr.CarryParams(), window_s=2.0, noise_block_s=0.5, noise_n_blocks=2, reseed_every=0)
SP = sn.SlowNoiseParams(piece_s=0.25, step_s=0.5, half_width_h=2 / 3600)


def _binary(tmp_path, n=150_000):
    rng = np.random.default_rng(0)
    rec = si.NumpyRecording(rng.normal(size=(n, 12)).astype(np.float32) * 4, sampling_frequency=FS)
    rec.set_property("group", np.repeat([0, 1, 2], 4))
    rec = rec.save(folder=tmp_path / "binary", format="binary")
    t = np.arange(90) - 30
    shape = -np.exp(-(t / 4.0) ** 2) + 0.4 * np.exp(-((t - 12) / 8.0) ** 2)
    T = (shape[None, :, None] * rng.uniform(5, 40, size=(3, 1, 4))).astype(np.float32)
    return tmp_path / "binary", rec, cr.Bank(np.arange(3), np.array([0, 0, 1]), T)


def test_trace_measures_the_carrys_noise(tmp_path) -> None:
    path, rec, bank = _binary(tmp_path)
    W = np.eye(12, dtype=np.float32) / 4
    bank_w = bank.whitened(W, np.repeat([0, 1, 2], 4))
    tr = sn.noise_trace(path, W, bank_w, carry_params=CP, params=SP, n_jobs=1)
    assert tr["sigma_window"].shape == (3, 3)
    assert tr["frames"].tolist() == list(range(0, 150_000, 15_000))
    whitened = cr.whitened_recording(rec, W)
    x = cp.load_tetrode_traces(whitened, 0, 30_000, 37_500)
    np.testing.assert_allclose(tr["sigma"][2, :2], cr.mf_noise(x, bank_w.T[:2]))
    cr.run_carry(path, W, bank_w, tmp_path / "carry", params=dataclasses.replace(CP, retire_min_accepted=0),
                 windows=range(1), n_jobs=1, workers=1)
    np.testing.assert_allclose(tr["sigma_window"][0], np.load(tmp_path / "carry" / "bankin_w00.npz")["sigma"])


def _trace(course, offsets, group, *, per_window):
    sigma = np.exp(np.asarray(course)[:, None] + np.asarray(offsets)[None, :])
    n = len(course)
    window = np.stack([np.median(sigma[k:k + per_window], axis=0) for k in range(0, n, per_window)])
    return {"ids": np.arange(len(offsets)), "group": np.asarray(group),
            "frames": np.arange(n, dtype=np.int64) * int(SP.step_s * FS), "sigma": sigma, "sigma_window": window}


def test_table_holds_the_noise_at_the_quiet_level_plus_one_constant_per_tetrode() -> None:
    course = np.tile([0.0, 0.0, 0.0, 0.0, 0.3, 0.3, 0.3, 0.3], 10)
    tr = _trace(course, [0.1, -0.2, 0.0, 1.0], [0, 0, 0, 1], per_window=4)
    t = sn.noise_scale_table(tr, range(3), fs=FS, carry_params=CP, params=SP).set_index(["window", "group"])
    level = np.exp(t.loc[(slice(None), 0), "log_level"].to_numpy())
    assert np.ptp(level) < 1e-12
    scale = t.loc[(slice(None), 0), "scale"].to_numpy()
    np.testing.assert_allclose(scale[1::2] / scale[::2], np.exp(-0.3))
    np.testing.assert_allclose(t["lift"].dropna().unique(), np.median(course))
    np.testing.assert_allclose(scale[::2] * tr["sigma_window"][::2, 2], level[::2])
    assert t.loc[(slice(None), 0), "n_units"].eq(3).all()
    assert t.loc[(slice(None), 2), "filled"].eq(1).all() and t["filled"].sum() == 20
    np.testing.assert_allclose(t.loc[(slice(None), 2), "scale"], scale)


def test_table_leaves_out_pieces_in_bad_periods() -> None:
    course = np.zeros(40)
    tr = _trace(course, [0.0], [0], per_window=4)
    step, piece = int(SP.step_s * FS), int(SP.piece_s * FS)
    clean = sn.noise_scale_table(tr, [0], fs=FS, carry_params=CP, params=SP)
    tr["sigma"][8:16] = 0.01
    dirty = sn.noise_scale_table(tr, [0], fs=FS, carry_params=CP, params=SP)
    assert not np.allclose(dirty["scale"], clean["scale"])
    bad = {0: [(8 * step + piece - 1, 8 * step + piece), (9 * step, 15 * step + 1)]}
    cut = sn.noise_scale_table(tr, [0], fs=FS, bad_periods=bad, carry_params=CP, params=SP)
    np.testing.assert_allclose(cut["scale"], clean["scale"])
    assert cut["pieces"].sum() < clean["pieces"].sum()
    assert sn._clear(np.array([0, 10, 20]), 5, [(5, 10), (24, 30)]).tolist() == [True, True, False]


def test_a_tetrode_bad_throughout_a_span_takes_the_others_factor() -> None:
    tr = _trace(np.zeros(40), [0.0, 0.0], [0, 1], per_window=4)
    bad = {0: [(0, 24 * int(SP.step_s * FS))]}
    t = sn.noise_scale_table(tr, [0, 1], fs=FS, bad_periods=bad, carry_params=CP, params=SP)
    g0 = t[t["group"] == 0]
    assert g0["filled"].tolist() == [1] * 5 + [0] * 5
    assert np.isfinite(t["scale"]).all()
    with pytest.raises(ValueError, match="no tetrode has a slow noise level"):
        sn.noise_scale_table(tr, [0, 1], fs=FS, bad_periods={0: bad[0], 1: bad[0]}, carry_params=CP, params=SP)


def test_warnings_name_a_short_recording_a_moving_level_and_filled_tetrodes() -> None:
    hours = 3600 * FS
    flat = sn.noise_scale_table(_trace(np.zeros(80), [0.0, 0.1], [0, 1], per_window=4), [0, 1], fs=FS,
                                carry_params=CP, params=SP)
    assert sn.table_warnings(flat, 48 * hours, FS) == []
    assert "shorter than the 12 h span" in sn.table_warnings(flat, 5.5 * hours, FS)[0]
    course = np.r_[np.zeros(30), np.full(20, 0.2), np.zeros(30)]
    moved = sn.noise_scale_table(_trace(course, [0.0, 0.1], [0, 1], per_window=4), [0, 1, 7], fs=FS,
                                 carry_params=CP, params=SP)
    np.testing.assert_allclose(sn.shared_range(moved), 0.2)
    msgs = sn.table_warnings(moved, 48 * hours, FS)
    assert "on all tetrodes together" in msgs[0] and "group 7 in 20 windows" in msgs[1] and len(msgs) == 2


def test_make_noise_scale_writes_a_table_the_carry_reads_and_refuses_another(tmp_path) -> None:
    path, _, bank = _binary(tmp_path)
    W = np.eye(12, dtype=np.float32) / 4
    bank_w = bank.whitened(W, np.repeat([0, 1, 2], 4))
    kw = {"carry_params": CP, "n_jobs": 1}
    out = sn.make_noise_scale(tmp_path, path, W, bank_w, params=SP, inputs={"bank": "b.npz"}, **kw)
    scale = cr.read_noise_scale(out)
    assert set(scale) == {(w, g) for w in range(3) for g in range(3)}
    info = json.loads((tmp_path / sn.PARAMS_FILENAME).read_text())
    assert info["inputs"] == {"bank": "b.npz"}
    assert info["warnings"] == ["factors taken from the other tetrodes' median: group 2 in 3 windows"]
    stamp = out.stat().st_mtime_ns
    assert sn.make_noise_scale(tmp_path, path, W, bank_w, params=SP, **kw).stat().st_mtime_ns == stamp
    with pytest.raises(ValueError, match="made another way"):
        sn.make_noise_scale(tmp_path, path, W, bank_w, params=dataclasses.replace(SP, quantile=0.2), **kw)
    run = {"params": dataclasses.replace(CP, retire_min_accepted=0), "windows": range(2), "n_jobs": 1, "workers": 1}
    cr.run_carry(path, W, bank_w, tmp_path / "carry", noise_scale=scale, **run)
    cr.run_carry(path, W, bank_w, tmp_path / "carry", noise_scale=scale, **run)
    for other in (None, {k: 1.01 * v for k, v in scale.items()}):
        with pytest.raises(ValueError, match="carried with another noise_scale"):
            cr.run_carry(path, W, bank_w, tmp_path / "carry", noise_scale=other, **run)


def test_record_input_adds_one_input(tmp_path) -> None:
    f = tmp_path / "carry_params.json"
    cr.write_run_info(f, cr.CarryParams(), bank="b.npz")
    cr.record_input(f, "noise_scale", tmp_path / "noise_scale.csv")
    assert json.loads(f.read_text())["inputs"] == {"bank": "b.npz", "noise_scale": str(tmp_path / "noise_scale.csv")}
