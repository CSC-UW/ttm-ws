import pickle

import numpy as np
import pytest
import spikeinterface as si
from spikeinterface.core.base import BaseExtractor
from ttm import periodic_subtraction as ps
from ttm.periodic import PeriodicSignal

FS = 30000.0
N_CH = 16
GROUPS = np.repeat(np.arange(4), 4)
CLOCK = PeriodicSignal("clock100", period_samples=300)
BURSTS = PeriodicSignal("bursts20", freq_hz=(20.04, 20.09), carrier_hz=(7000.0, 8600.0), window_ms=(2.5, 4.0))
PARAMS = ps.SubtractionParams(block_s=10.0)


def _spike():
    t = np.arange(45) / FS
    return (-80 * np.exp(-((t - 0.0005) / 0.0002) ** 2) + 25 * np.exp(-((t - 0.0009) / 0.0003) ** 2))


def _scene(duration_s=25.0, seed=0, artifact=None, skip=()):
    """Noise plus spikes on TT1 (``clean``); the traces to clean, that plus a 300-sample cycle and a
    slow transient at each 20.06 Hz burst; the detection traces, ``clean`` plus a 7.8 kHz burst there.
    ``artifact`` (group, start, end) adds a loud 7.6 kHz tone to both."""
    rng = np.random.default_rng(seed)
    n = int(duration_s * FS)
    clean = rng.normal(0, 10, (n, N_CH)).astype(np.float32)
    spike_frames = np.sort(rng.choice(np.arange(100, n - 100), 300, replace=False))
    sp = _spike()
    for f in spike_frames:
        clean[f:f + sp.size, :4] += sp[:, None] * np.array([1.0, 0.7, 0.5, 0.3])
    clock = rng.normal(0, 4, (300, N_CH))[np.arange(n) % 300]
    t = np.arange(150) / FS
    carrier = np.sin(2 * np.pi * 7800 * t[:75]) * np.hanning(75)
    slow = np.sin(2 * np.pi * 1200 * t) * np.hanning(150)
    amp = rng.uniform(20, 40, N_CH)
    x, det = clean + clock, clean.copy()
    starts = np.delete((np.arange(0.013, duration_s - 0.01, 1 / 20.06) * FS).astype(int), list(skip))
    for a in starts:
        det[a:a + 75] += carrier[:, None] * amp
        x[a:a + 150] += slow[:, None] * amp
    if artifact is not None:
        g, a, b = artifact
        tone = 300 * np.sin(2 * np.pi * 7600 * np.arange(b - a) / FS)[:, None]
        x[a:b, GROUPS == g] += tone
        det[a:b, GROUPS == g] += tone
    return x.astype(np.float32), det.astype(np.float32), clean, spike_frames, starts


def _rec(x):
    r = si.NumpyRecording([x], sampling_frequency=FS)
    r.set_property("group", GROUPS)
    return r


def _spike_amplitude(y, frames):
    sp = _spike()
    return np.array([y[f:f + sp.size, 0] @ sp for f in frames]) / (sp @ sp)


def test_block_subtraction_removes_both_signals_and_keeps_spikes():
    x, det, clean, spikes, starts = _scene()
    y, stats = ps.subtract_block(x, det, 0, GROUPS, [CLOCK, BURSTS], FS, PARAMS)
    resid = np.sqrt(((y - clean) ** 2).mean())
    signal = np.sqrt(((x - clean) ** 2).mean())
    assert resid < 0.1 * signal
    assert stats["bursts20"]["found"] == stats["bursts20"]["subtracted"] == starts.size
    kept = _spike_amplitude(y, spikes) / _spike_amplitude(clean, spikes)
    assert np.median(kept) > 0.99 and kept.min() > 0.9


def test_recording_reads_any_span_as_whole_blocks():
    x, det, _, _, _ = _scene()
    rec = ps.PeriodicSubtractionRecording(_rec(x), _rec(det), [CLOCK, BURSTS], params=PARAMS)
    assert rec.block_frames == 300_000
    full = rec.get_traces()
    for a, b in [(0, 1000), (299_000, 301_000), (123_456, 650_001), (740_000, 750_000)]:
        np.testing.assert_array_equal(rec.get_traces(start_frame=a, end_frame=b), full[a:b])
    b0 = 300_000
    m = int(PARAMS.margin_s * FS)
    y, _ = ps.subtract_block(x[b0 - m:b0 + 300_000 + m], det[b0 - m:b0 + 300_000 + m], b0 - m, GROUPS,
                             [CLOCK, BURSTS], FS, PARAMS)
    np.testing.assert_array_equal(full[b0:b0 + 300_000], y[m:m + 300_000])
    np.testing.assert_array_equal(rec.get_traces(start_frame=10, end_frame=20, channel_ids=[3, 5]),
                                  full[10:20][:, [3, 5]])


def test_bad_period_artifact_stays_out_of_the_means_and_the_threshold():
    art = (1, 400_000, 430_000)
    x, det, _, _, _ = _scene(artifact=art)
    x0, det0, _, _, _ = _scene()
    sl = slice(300_000, 600_000)
    ref, _ = ps.subtract_block(x0[sl], det0[sl], sl.start, GROUPS, [CLOCK, BURSTS], FS, PARAMS)
    bad = {1: [(art[1], art[2])]}
    y, stats = ps.subtract_block(x[sl], det[sl], sl.start, GROUPS, [CLOCK, BURSTS], FS, PARAMS, bad)
    y0, stats0 = ps.subtract_block(x[sl], det[sl], sl.start, GROUPS, [CLOCK, BURSTS], FS, PARAMS)
    outside = np.ones(300_000, bool)
    outside[art[1] - sl.start - 300:art[2] - sl.start + 300] = False
    tt2 = GROUPS == 1
    err = np.abs(y[outside][:, tt2] - ref[outside][:, tt2]).max()
    err0 = np.abs(y0[outside][:, tt2] - ref[outside][:, tt2]).max()
    assert 10 * err < err0
    assert np.abs(y[:, ~tt2] - ref[:, ~tt2]).max() < 10 * err + 1
    assert stats["bursts20"]["threshold"] < stats0["bursts20"]["threshold"]


def test_tetrode_and_channel_without_good_spans_are_left_alone():
    x, det, _, _, _ = _scene(duration_s=12.0)
    bad = {2: [(0, x.shape[0])]}
    y, stats = ps.subtract_block(x, det, 0, GROUPS, [CLOCK, BURSTS], FS, PARAMS, bad)
    np.testing.assert_array_equal(y[:, GROUPS == 2], x[:, GROUPS == 2])
    assert stats["clock100"]["channels_kept"] == 4 and stats["bursts20"]["tetrodes_kept"] == 1


def test_train_filter_drops_isolated_peaks():
    peaks = np.array([0, 1495, 2990, 10000, 11495, 20000])
    prev, nxt = ps.train_neighbours(peaks, FS, (20.04, 20.09), 2.0)
    assert (prev | nxt).tolist() == [True, True, True, True, True, False]
    assert (prev & nxt).tolist() == [False, True, False, False, False, False]


def test_recording_serializes_pickles_and_saves(tmp_path):
    x, det, _, _, _ = _scene()
    stats = tmp_path / "stats"
    on_disk = [_rec(v).save(folder=tmp_path / k, progress_bar=False) for k, v in [("x", x), ("det", det)]]
    rec = ps.PeriodicSubtractionRecording(*on_disk, [CLOCK, BURSTS], bad_periods={1: [(400_000, 430_000)]},
                                          params=PARAMS, stats_dir=stats)
    full = rec.get_traces()
    assert rec.check_serializability("json")
    rec.dump_to_json(tmp_path / "rec.json")
    np.testing.assert_array_equal(si.load(tmp_path / "rec.json").get_traces(), full)
    np.testing.assert_array_equal(BaseExtractor.from_dict(rec.to_dict(recursive=True)).get_traces(), full)
    np.testing.assert_array_equal(pickle.loads(pickle.dumps(rec)).get_traces(), full)
    saved = rec.save(format="binary", folder=tmp_path / "bin", chunk_size=rec.block_frames, n_jobs=2,
                     progress_bar=False)
    np.testing.assert_array_equal(saved.get_traces(), full)
    df = ps.collect_stats(stats, tmp_path / ps.STATS_FILENAME)
    assert df["start_frame"].tolist() == [0, 300_000, 600_000] and not stats.exists()
    assert {"clock100_channels_kept", "bursts20_found", "bursts20_subtracted"} <= set(df.columns)


def test_clock_only_needs_no_detection():
    x, _, _, _, _ = _scene(duration_s=12.0)
    rec = ps.PeriodicSubtractionRecording(_rec(x), None, [CLOCK], params=PARAMS)
    assert rec.get_traces(start_frame=0, end_frame=1000).shape == (1000, N_CH)
    with pytest.raises(ValueError, match="detection"):
        ps.PeriodicSubtractionRecording(_rec(x), None, [CLOCK, BURSTS], params=PARAMS)
    with pytest.raises(ValueError, match="no subtractable"):
        ps.PeriodicSubtractionRecording(_rec(x), None, [PeriodicSignal("f", freq_hz=(20.0, 20.1))])


def test_burst_fields_go_together_and_only_with_freq():
    assert CLOCK.subtractable and BURSTS.subtractable
    assert not PeriodicSignal("f", freq_hz=(20.0, 20.1)).subtractable
    with pytest.raises(ValueError, match="go together"):
        PeriodicSignal("f", freq_hz=(20.0, 20.1), carrier_hz=(7000.0, 8600.0))
    with pytest.raises(ValueError, match="free-running"):
        PeriodicSignal("c", period_samples=300, carrier_hz=(7000.0, 8600.0), window_ms=(2.5, 4.0))
    s = PeriodicSignal.from_manifest({"name": "b", "freqHz": [20.04, 20.09], "carrierHz": [7000, 8600],
                                      "windowMs": [2.5, 4]})
    assert s == BURSTS.__class__("b", freq_hz=(20.04, 20.09), carrier_hz=(7000.0, 8600.0), window_ms=(2.5, 4.0))


def test_burst_next_to_a_missing_one_inside_a_bad_period_is_subtracted():
    x, det, _, _, starts = _scene(duration_s=12.0, skip=[100])
    a = starts[100]
    bad = {1: [(a - 3000, a + 3000)]}
    _, stats = ps.subtract_block(x, det, 0, GROUPS, [CLOCK, BURSTS], FS, PARAMS, bad)
    assert stats["bursts20"]["found"] == starts.size
    assert stats["bursts20"]["subtracted"] == starts.size


def test_too_few_good_cycles_leave_the_cycle():
    rng = np.random.default_rng(3)
    x = rng.normal(0, 1, (300_000, 2)).astype(np.float32) + np.sin(np.arange(300_000) * 2 * np.pi / 300)[:, None]
    good = np.ones(x.shape, bool)
    good[90_000:, 1] = False
    m = ps.clock_mean(x, 0, 300, good, min_cycles=500)
    assert np.abs(m[:, 0]).max() > 0.5 and not m[:, 1].any()
    assert np.abs(ps.clock_mean(x, 0, 300, good, min_cycles=100)[:, 1]).max() > 0.5
