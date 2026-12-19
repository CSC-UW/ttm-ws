import dataclasses
import pathlib

import numpy as np
import pytest

pytest.importorskip("spikeinterface.sortingcomponents")
import spikeinterface as si
from ttm import carry as cr

FS = 30000.0
P = cr.CarryParams()


def _template(seed=0, n_ch=4):
    rng = np.random.default_rng(seed)
    t = np.arange(P.nbefore + P.nafter) - P.nbefore
    shape = -np.exp(-(t / 4.0) ** 2) + 0.4 * np.exp(-((t - 12) / 8.0) ** 2)
    return (shape[:, None] * rng.uniform(0.5, 1.5, size=n_ch)[None, :] * 12).astype(np.float32)


def _tetrode(n=300_000, frames=(), amps=(), T=None, seed=1):
    rng = np.random.default_rng(seed)
    x = rng.normal(size=(n, 4)).astype(np.float32)
    if len(frames):
        cr.add_spikes(x, np.asarray(frames, np.int64), np.zeros(len(frames), np.int64),
                      np.asarray(amps, np.float32), T[None], P.nbefore)
    return x


def _run(x, frames, amps, T, *, pulses=None, bad=(), params=P):
    frames = np.asarray(frames, np.int64)
    sigma = cr.mf_noise(x, T[None])
    return cr.tetrode_window(x, 0, frames, np.zeros(frames.size, np.int64), np.asarray(amps, np.float64), T[None],
                             sigma, params, fs=FS, pulses=pulses, bad=bad)


def test_admission_floors_bad_periods_and_refractory() -> None:
    T = _template()
    real = np.arange(1000, 290_000, 1500)
    x = _tetrode(frames=real, amps=np.ones(real.size), T=T)
    noise_fits = np.arange(1700, 290_000, 15000)
    twins = real[:10] + 20
    frames = np.r_[real, noise_fits, twins]
    amps = np.r_[np.ones(real.size), np.full(noise_fits.size, 0.6), np.full(twins.size, 0.1)]
    o = np.argsort(frames, kind="stable")
    r = _run(x, frames[o], amps[o], T, bad=[(100_000, 110_000)])
    reason = np.empty_like(r["reason"])
    reason[o] = r["reason"]
    n = real.size
    in_bad = (real >= 100_000) & (real < 110_000)
    assert (reason[:n][in_bad] == cr.REASON_BAD_PERIOD).all()
    assert (reason[:n][~in_bad] == cr.REASON_ACCEPTED).mean() > 0.98
    assert (reason[n:n + noise_fits.size] != cr.REASON_ACCEPTED).all()
    assert (reason[n + noise_fits.size:] != cr.REASON_ACCEPTED).all()


def test_refractory_keeps_the_higher_snr_spike() -> None:
    T = _template()
    real = np.arange(1000, 290_000, 1500)
    x = _tetrode(frames=real, amps=np.ones(real.size), T=T)
    early = real[:20] - 30
    frames = np.sort(np.r_[real, early])
    amps = np.ones(frames.size)
    r = _run(x, frames, amps, T)
    acc = frames[r["reason"] == cr.REASON_ACCEPTED]
    assert np.isin(real[:20], acc).all()
    assert not np.isin(early, acc).any()
    assert (r["reason"][np.isin(frames, early)] != cr.REASON_ACCEPTED).all()


def test_rebuild_blends_toward_the_window_mean() -> None:
    T = _template()
    T_true = T * 1.3
    real = np.arange(1000, 290_000, 500)
    x = _tetrode(frames=real, amps=np.ones(real.size), T=T_true)
    r = _run(x, real, np.full(real.size, 1.3), T)
    assert r["n_used"][0] == P.rebuild_max_spikes
    expected = 0.8 * T + 0.2 * T_true
    np.testing.assert_allclose(r["newT"][0], expected, atol=0.25)
    frozen = _run(x, real, np.full(real.size, 1.3), T, params=dataclasses.replace(P, blend=0.0))
    np.testing.assert_allclose(frozen["newT"][0], T, atol=1e-5)


def test_relaxed_rule_inside_pulses_only_for_units_that_fire_through_them() -> None:
    T = _template()
    on = np.arange(10_000, 290_000, 30_000)
    off = on + int(0.207 * FS)
    outside = np.arange(2000, 290_000, 3000)
    outside = outside[~cr.in_intervals(outside, on, off + 3000)]
    inside = np.concatenate([np.arange(o + 600, f, 200) for o, f in zip(on, off)])
    small = 0.45
    x = _tetrode(frames=np.r_[outside, inside], amps=np.r_[np.ones(outside.size), np.full(inside.size, small)], T=T)
    frames = np.sort(np.r_[outside, inside])
    amps = np.where(np.isin(frames, inside), small, 1.0)
    without = _run(x, frames, amps, T)
    with_pulses = _run(x, frames, amps, T, pulses=(on, off))
    is_in = np.isin(frames, inside)
    assert (without["reason"][is_in] == cr.REASON_ACCEPTED).mean() < 0.2
    assert with_pulses["sustained"] == [0]
    assert (with_pulses["reason"][is_in] == cr.REASON_ACCEPTED).mean() > 0.9


def _sustained_case(post_ms=(2, 4, 20, 60)):
    """A unit firing half-size spikes through 207 ms pulses, with half-size fits at ``post_ms`` after
    each offset, and full-size spikes elsewhere."""
    T = _template()
    on = np.arange(10_000, 290_000, 30_000)
    off = on + int(0.207 * FS)
    outside = np.arange(2000, 290_000, 3000)
    outside = outside[~cr.in_intervals(outside, on, off + 3000)]
    inside = np.concatenate([np.arange(o + 600, f, 200) for o, f in zip(on, off)])
    after = {ms: off + int(ms * 1e-3 * FS) for ms in post_ms}
    small = np.r_[inside, *after.values()]
    x = _tetrode(frames=np.r_[outside, small], amps=np.r_[np.ones(outside.size), np.full(small.size, 0.45)], T=T)
    frames = np.sort(np.r_[outside, small])
    amps = np.where(np.isin(frames, small), 0.45, 1.0)
    return T, x, frames, amps, (on, off), inside, after


def test_relaxed_span_ends_pulse_relax_post_ms_after_the_offset() -> None:
    T, x, frames, amps, pulses, inside, after = _sustained_case()
    r = _run(x, frames, amps, T, pulses=pulses)
    assert r["sustained"] == [0]
    acc = r["reason"] == cr.REASON_ACCEPTED
    assert acc[np.isin(frames, inside)].mean() > 0.9
    assert acc[np.isin(frames, after[2])].mean() > 0.9 and acc[np.isin(frames, after[4])].mean() > 0.9
    assert not acc[np.isin(frames, after[20])].any() and not acc[np.isin(frames, after[60])].any()
    wide = _run(x, frames, amps, T, pulses=pulses, params=dataclasses.replace(P, pulse_relax_post_ms=100.0))
    assert (wide["reason"][np.isin(frames, after[60])] == cr.REASON_ACCEPTED).mean() > 0.9


def test_without_the_pulse_rule_pulse_times_still_stay_out_of_the_floor() -> None:
    T, x, frames, amps, pulses, inside, _ = _sustained_case(post_ms=())
    off_rule = dataclasses.replace(P, pulse_relax=False)
    r = _run(x, frames, amps, T, pulses=pulses, params=off_rule)
    assert r["sustained"] == []
    assert (r["reason"][np.isin(frames, inside)] == cr.REASON_ACCEPTED).mean() < 0.2
    on = np.arange(10_000, 290_000, 30_000)
    off = on + int(0.207 * FS)
    outside = np.arange(2000, 290_000, 6000)
    outside = outside[~cr.in_intervals(outside, on, off + 3000)]
    inside = np.concatenate([np.arange(o + 600, f, 450) for o, f in zip(on, off)])
    frames = np.sort(np.r_[outside, inside])
    amps = np.where(np.isin(frames, inside), 0.45, 1.0)
    assert np.isin(frames, inside).mean() > 0.5

    def admit(pulses):
        return cr.admit(frames, np.zeros(frames.size, np.int64), amps, np.full(frames.size, 10.0),
                        np.ones(frames.size), 1, off_rule, fs=FS, a=0, n_frames=300_000, pulses=pulses)[0]

    assert (admit((on, off))[np.isin(frames, inside)] == cr.REASON_FLOOR).all()
    assert (admit(None)[np.isin(frames, inside)] == cr.REASON_ACCEPTED).all()


def test_pulse_rule_takes_no_fit_inside_a_bad_period() -> None:
    T, x, frames, amps, pulses, inside, _ = _sustained_case(post_ms=())
    on, off = pulses
    bad = [(int(on[2]), int(off[2]))]
    r = _run(x, frames, amps, T, pulses=pulses, bad=bad)
    in_bad = cr.in_intervals(frames, np.array([bad[0][0]]), np.array([bad[0][1]]))
    assert r["sustained"] == [0]
    assert not (r["reason"][in_bad] == cr.REASON_ACCEPTED).any()
    assert (r["reason"][np.isin(frames, inside) & ~in_bad] == cr.REASON_ACCEPTED).mean() > 0.9


def test_run_info_reads_the_single_pulse_span_of_older_runs(tmp_path) -> None:
    import json

    path = tmp_path / "carry_params.json"
    old = P.to_dict()
    for k in ("pulse_exclude_post_ms", "pulse_relax", "pulse_relax_post_ms"):
        old.pop(k)
    old["pulse_post_ms"] = 100.0
    old = {(f"driven_{k[10:]}" if k.startswith("sustained_") else k): v for k, v in old.items()}
    assert "driven_start_ms" in old
    path.write_text(json.dumps({"params": old, "inputs": {}}))
    cr.write_run_info(path, dataclasses.replace(P, pulse_relax_post_ms=100.0))
    with pytest.raises(ValueError, match="different parameters"):
        cr.write_run_info(path, P)
    assert cr.record_readmit(path, P) == {"pulse_relax_post_ms": (100.0, 5.0)}
    info = json.loads(path.read_text())
    assert info["params"] == P.to_dict() and info["carried_with"] == old
    cr.write_run_info(path, P)
    with pytest.raises(ValueError, match="cannot change"):
        cr.record_readmit(path, dataclasses.replace(P, pulse_exclude_post_ms=50.0))
    no_noise = {k: v for k, v in old.items() if k != "seed_noise_chunk_s"}
    assert cr._params_dict(no_noise)["seed_noise_chunk_s"] is None


def _binary(tmp_path, n=4 * 60_000):
    T0, T1 = _template(0), _template(3)
    rng = np.random.default_rng(5)
    x = rng.normal(size=(n, 8)).astype(np.float32) * 4
    f0 = np.arange(500, n - 500, 700)
    f1 = np.arange(850, n - 500, 1100)
    for f, T, ch in ((f0, T0, slice(0, 4)), (f1, T1, slice(4, 8))):
        y = np.zeros((n, 4), np.float32)
        cr.add_spikes(y, f, np.zeros(f.size, np.int64), np.full(f.size, 3.0, np.float32), T[None], P.nbefore)
        x[:, ch] += y
    rec = si.NumpyRecording(x, sampling_frequency=FS)
    rec.set_property("group", np.repeat([0, 1], 4))
    rec = rec.save(folder=tmp_path / "binary", format="binary")
    return tmp_path / "binary", rec, cr.Bank(np.array([0, 1]), np.array([0, 1]), np.stack([T0, T1]) * 3)


def test_carry_writes_each_window_and_resumes(tmp_path) -> None:
    path, rec, bank = _binary(tmp_path)
    params = dataclasses.replace(P, window_s=2.0, whiten_s=2.0, reseed_every=0, rebuild_min_accepted=20,
                                 rebuild_min_selected=10, rel_min_lead=10, retire_min_accepted=0)
    W = cr.whitening_matrix(rec, params)
    groups = np.asarray(rec.get_property("group")).astype(int)
    bank_w = bank.whitened(W, groups)
    out = tmp_path / "carry"
    cr.run_carry(path, W, bank_w, out, params=params, windows=range(0, 2), n_jobs=1, workers=1)
    first = {f.name: np.load(f)["frame"] for f in out.glob("spikes_w*.npz")}
    assert sorted(first) == ["spikes_w00.npz", "spikes_w01.npz"]
    acc = np.load(out / "spikes_w00.npz")["reason"] == 0
    assert acc.sum() > 100
    mtime = (out / "spikes_w00.npz").stat().st_mtime_ns
    cr.run_carry(path, W, bank_w, out, params=params, windows=range(0, 4), n_jobs=1, workers=1)
    assert (out / "spikes_w00.npz").stat().st_mtime_ns == mtime
    assert (out / "spikes_w03.npz").exists()
    full = tmp_path / "carry_full"
    cr.run_carry(path, W, bank_w, full, params=params, windows=range(0, 4), n_jobs=1, workers=1)
    for w in range(4):
        a, b = np.load(out / f"spikes_w{w:02d}.npz"), np.load(full / f"spikes_w{w:02d}.npz")
        np.testing.assert_array_equal(a["frame"], b["frame"])
        np.testing.assert_array_equal(a["reason"], b["reason"])
    s = cr.export_sorting(out, tmp_path / "sorting", FS)
    assert s.get_num_units() == 2 and list(s.get_property("group")) == [0, 1]


def test_readmit_replays_the_carry_and_applies_new_pulse_parameters(tmp_path) -> None:
    path, rec, bank = _binary(tmp_path)
    params = dataclasses.replace(P, window_s=2.0, whiten_s=2.0, reseed_every=0, rebuild_min_accepted=20,
                                 rebuild_min_selected=10, rel_min_lead=10, sustained_min_spikes=5,
                                 retire_min_accepted=0)
    W = cr.whitening_matrix(rec, params)
    groups = np.asarray(rec.get_property("group")).astype(int)
    on = np.arange(3_000, rec.get_num_frames() - 10_000, 9_000)
    pulses = (on, on + 3_000)
    out = tmp_path / "carry"
    cr.run_carry(path, W, bank.whitened(W, groups), out, params=params, windows=range(4), pulses=pulses,
                 bad_periods={0: [(20_000, 25_000)]}, n_jobs=1, workers=1)
    saved = {w: np.load(out / f"spikes_w{w:02d}.npz")["reason"] for w in range(4)}
    for w in range(4):
        z = np.load(out / f"spikes_w{w:02d}.npz")
        r, _ = cr.readmit_window(z, cr.Bank.load(out / f"bankin_w{w:02d}.npz"), params, fs=FS,
                                 a=w * 60_000, n_frames=60_000, pulses=pulses, bad_periods={0: [(20_000, 25_000)]})
        np.testing.assert_array_equal(r, saved[w])
    cr.readmit_carry(out, dataclasses.replace(params, pulse_relax=False), fs=FS, n_frames=rec.get_num_frames(),
                     pulses=pulses, bad_periods={0: [(20_000, 25_000)]})
    for w in range(4):
        z = np.load(out / f"spikes_w{w:02d}.npz")
        np.testing.assert_array_equal(z["reason_carry"], saved[w])
        assert z["frame"].size == saved[w].size


def test_channel_noise_is_the_mean_chunk_mad_clear_of_bad_periods() -> None:
    rng = np.random.default_rng(3)
    sd = np.array([1.0, 2.0, 3.0, 4.0, 1.5, 1.5, 1.5, 1.5])
    x = (rng.normal(size=(60_000, 8)) * sd).astype(np.float32)
    x[30_000:33_000, :4] += 200 * rng.normal(size=(3_000, 4)).astype(np.float32)
    rec = si.NumpyRecording(x, sampling_frequency=FS)
    rec.set_property("group", np.repeat([0, 1], 4))
    clean = cr.channel_noise(rec, {0: [(30_000, 33_000)]}, n_jobs=2)
    np.testing.assert_allclose(clean, sd, rtol=0.03)
    loud = cr.channel_noise(rec, None, n_jobs=2)
    assert (loud[:4] > clean[:4] * 1.05).all()
    np.testing.assert_allclose(loud[4:], clean[4:])
    assert cr.window_bad_periods({0: [(10, 50), (90, 200)], 1: [(300, 400)]}, 40, 100) == {0: [(0, 10), (50, 60)]}


def test_seed_snr_divides_by_the_given_noise() -> None:
    T = _template()
    f = np.arange(1000, 290_000, 1500)
    x = _tetrode(frames=f, amps=np.full(f.size, 6.0), T=T)
    from probeinterface import Probe

    rec = si.NumpyRecording(x, sampling_frequency=FS)
    probe = Probe(ndim=2)
    probe.set_contacts(positions=np.array([[0, 0], [20, 0], [0, 20], [20, 20]], float), shapes="circle",
                       shape_params={"radius": 5})
    probe.set_device_channel_indices(np.arange(4))
    rec.set_probe(probe)
    rec.set_property("group", np.zeros(4, int))
    sorting = si.NumpySorting.from_samples_and_labels([f + P.nbefore], [np.zeros(f.size, int)], FS)
    sorting.set_property("group", np.array([0]))
    _, snr1 = cr.unit_templates(sorting, rec, n_jobs=1, noise=np.ones(4))
    _, snr2 = cr.unit_templates(sorting, rec, n_jobs=1, noise=np.full(4, 2.0))
    _, again = cr.unit_templates(sorting, rec, n_jobs=1, noise=np.ones(4))
    np.testing.assert_allclose(snr2, snr1 / 2, rtol=1e-5)
    np.testing.assert_array_equal(snr1, again)


def test_seed_templates_use_every_spike_and_each_tetrode_only_its_own() -> None:
    from probeinterface import Probe

    f0, f1 = np.arange(1000, 290_000, 250), np.arange(1100, 290_000, 300)
    x = np.c_[_tetrode(frames=f0, amps=np.full(f0.size, 6.0), T=_template(0), seed=1),
              _tetrode(frames=f1, amps=np.full(f1.size, 6.0), T=_template(1), seed=2)]
    rec = si.NumpyRecording(x, sampling_frequency=FS)
    probe = Probe(ndim=2)
    pos = np.array([[0, 0], [20, 0], [0, 20], [20, 20]], float)
    probe.set_contacts(positions=np.r_[pos, pos + 500], shapes="circle", shape_params={"radius": 5})
    probe.set_device_channel_indices(np.arange(8))
    rec.set_probe(probe, in_place=True)
    rec.set_property("group", np.repeat([0, 1], 4))

    def sorting(split):
        s = si.NumpySorting.from_unit_dict([{0: f0[:split], 1: f0[split:], 2: f1}], FS)
        s.set_property("group", np.array([0, 0, 1]))
        return s

    dense, snr = cr.unit_templates(sorting(600), rec, n_jobs=1, noise=np.ones(8))
    exact = np.stack([x[t - P.nbefore:t + P.nafter, 4:] for t in f1]).mean(axis=0)
    np.testing.assert_allclose(dense[2][:, 4:], exact, rtol=1e-5, atol=1e-5)
    other, snr_other = cr.unit_templates(sorting(300), rec, n_jobs=1, noise=np.ones(8))
    np.testing.assert_array_equal(other[2], dense[2])
    assert snr_other[2] == snr[2]
    capped, _ = cr.unit_templates(sorting(600), rec, n_jobs=1, noise=np.ones(8), max_spikes=500)
    assert not np.array_equal(capped[2], dense[2])
    assert P.template_max_spikes is None and cr._params_dict({})["template_max_spikes"] == 500


def test_run_info_refuses_other_parameters(tmp_path) -> None:
    path = tmp_path / "carry_params.json"
    cr.write_run_info(path, P, binary="b")
    cr.write_run_info(path, P, binary="b")
    with pytest.raises(ValueError, match="different parameters"):
        cr.write_run_info(path, dataclasses.replace(P, blend=0.5))


@pytest.mark.parametrize("drop", [["5"], ["0", "1", "2", "3"]])
def test_carry_with_a_bad_wire_or_a_bad_tetrode_removed(tmp_path, drop) -> None:
    path, rec, bank = _binary(tmp_path)
    params = dataclasses.replace(P, window_s=2.0, whiten_s=2.0, reseed_every=0, rebuild_min_accepted=20,
                                 rebuild_min_selected=10, rel_min_lead=10)
    sub = cr.open_sorting_recording(path, drop)
    assert sub.get_num_channels() == 8 - len(drop)
    groups = np.asarray(sub.get_property("group")).astype(int)
    keep = [str(c) not in drop for c in rec.channel_ids]
    T = np.zeros_like(bank.T)
    for k, g in enumerate(bank.group):
        ch = np.flatnonzero(np.asarray(keep)[4 * g:4 * g + 4])
        T[k, :, :ch.size] = bank.T[k][:, ch]
    W = cr.whitening_matrix(sub, params)
    assert W.shape == (sub.get_num_channels(),) * 2
    for g in np.unique(groups):
        ch = np.flatnonzero(groups == g)
        blk = W[np.ix_(ch, ch)]
        assert blk.shape == (ch.size, ch.size)
    bank_w = cr.Bank(bank.ids, bank.group, T).whitened(W, groups)
    out = tmp_path / "carry"
    cr.run_carry(path, W, bank_w, out, params=params, windows=range(0, 2), drop_channel_ids=drop, n_jobs=1,
                 workers=1)
    z = np.load(out / "spikes_w00.npz")
    units = set(z["unit"][z["reason"] == 0].tolist())
    last = cr.Bank.load(out / "bank_w01.npz")
    if len(drop) == 4:
        assert units == {1} and last.ids.tolist() == [1]
    else:
        assert units == {0, 1}
        k = int(np.flatnonzero(last.ids == 1)[0])
        assert np.abs(last.T[k, :, 3]).max() == 0
        assert np.abs(last.T[k, :, :3]).max() > 0


def test_bad_channel_ids_resolve_channels_and_tetrodes() -> None:
    from ttm.sorting import bad_channel_ids

    rec = si.NumpyRecording(np.zeros((100, 8), np.float32), sampling_frequency=FS)
    rec.set_property("group", np.repeat([0, 1], 4))
    assert [str(c) for c in bad_channel_ids(rec, ["2"], ["TT2"])] == ["2", "4", "5", "6", "7"]
    with pytest.raises(ValueError, match="CH99"):
        bad_channel_ids(rec, ["CH99"])
    assert bad_channel_ids(rec, ["CH99"], missing="ignore") == []


def test_guard_amplitudes_resets_only_values_over_the_bound() -> None:
    a = np.array([0.3, 1.0, 9.9, 10.0, 10.1, 4.4e6])
    np.testing.assert_array_equal(cr.guard_amplitudes(a, P), [0.3, 1.0, 9.9, 10.0, 1.0, 1.0])
    np.testing.assert_array_equal(cr.guard_amplitudes(a, dataclasses.replace(P, amp_guard=None)), a)


def test_guard_scores_and_rebuilds_a_huge_fit_at_the_reset_amplitude(tmp_path, monkeypatch) -> None:
    path, rec, bank = _binary(tmp_path)
    params = dataclasses.replace(P, window_s=2.0, whiten_s=2.0, reseed_every=0, rebuild_min_accepted=20,
                                 rebuild_min_selected=10, rel_min_lead=10)
    W = cr.whitening_matrix(rec, params)
    bank_w = bank.whitened(W, np.asarray(rec.get_property("group")).astype(int))
    real = cr.match_window

    def matched_with(value):
        def match(*args, **kwargs):
            sp = real(*args, **kwargs).copy()
            k = np.flatnonzero(sp["cluster_index"] == 0)
            sp["amplitude"][k[k.size // 2]] = value
            return sp
        return match

    runs = {}
    for name, value, p in (("guarded", 1e6, params), ("unguarded", 1e6, dataclasses.replace(params, amp_guard=None)),
                           ("set_to_1", 1.0, params)):
        monkeypatch.setattr(cr, "match_window", matched_with(value))
        cr.run_carry(path, W, bank_w, tmp_path / name, params=p, windows=range(1), n_jobs=1, workers=1)
        runs[name] = (np.load(tmp_path / name / "spikes_w00.npz"), cr.Bank.load(tmp_path / name / "bank_w00.npz"))
    (g, gb), (u, _), (s, sb) = runs["guarded"], runs["unguarded"], runs["set_to_1"]
    k = np.argmax(g["a_matched"])
    assert g["a_matched"][k] == 1e6 and g["a"][k] == 1.0
    assert u["a"].max() == 1e6 and np.array_equal(u["a"], u["a_matched"])
    np.testing.assert_array_equal(g["a"], s["a"])
    np.testing.assert_array_equal(g["reason"], s["reason"])
    np.testing.assert_array_equal(gb.T, sb.T)


def test_runs_before_the_guard_read_as_unguarded_and_a_replay_keeps_their_guard(tmp_path) -> None:
    import json

    path = tmp_path / "carry_params.json"
    old = {k: v for k, v in P.to_dict().items() if k not in ("amp_guard", "amp_guard_to")}
    path.write_text(json.dumps({"params": old, "inputs": {}}))
    assert cr._params_dict(old)["amp_guard"] is None
    with pytest.raises(ValueError, match="different parameters"):
        cr.write_run_info(path, P)
    cr.write_run_info(path, dataclasses.replace(P, amp_guard=None))
    assert cr.record_readmit(path, dataclasses.replace(P, pulse_relax=False)) == {"pulse_relax": (True, False)}
    assert json.loads(path.read_text())["params"]["amp_guard"] is None


def test_package_versions_append_the_commit_of_a_git_install(tmp_path, monkeypatch) -> None:
    import json

    info = tmp_path / "fakepkg-1.2.3.dist-info"
    info.mkdir()
    (info / "METADATA").write_text("Metadata-Version: 2.1\nName: fakepkg\nVersion: 1.2.3\n")
    (info / "direct_url.json").write_text(json.dumps(
        {"url": "https://example.org/fakepkg.git",
         "vcs_info": {"vcs": "git", "commit_id": "0a15bb81eb6fd2a3994863bf422a3c1403dbc5e8"}}))
    monkeypatch.syspath_prepend(str(tmp_path))
    assert cr.package_versions(("fakepkg", "numpy", "no-such-package-ttm")) == {
        "fakepkg": "1.2.3+git.0a15bb81e", "numpy": np.__version__, "no-such-package-ttm": None}


def test_retired_units_after_low_windows_until_a_probe_window() -> None:
    p = dataclasses.replace(P, retire_min_accepted=100, retire_windows=2, retire_probe_every=6)
    ids = np.array([1, 2, 3, 4])
    history = {1: [500, 50, 40], 2: [50], 3: [40, 150], 4: []}
    assert cr.retired_units(ids, history, 5, p).tolist() == [True, False, False, False]
    assert not cr.retired_units(ids, history, 6, p).any()
    assert cr.retired_units(ids, history, 6, dataclasses.replace(p, retire_probe_every=0)).tolist() == [
        True, False, False, False]
    assert not cr.retired_units(ids, history, 5, dataclasses.replace(p, retire_min_accepted=0)).any()


def _silent_bank(bank):
    """``bank`` with a third unit on group 0 whose positive-going template matches nothing in ``_binary``."""
    t = np.arange(P.nbefore + P.nafter) - P.nbefore
    silent = np.zeros((P.nbefore + P.nafter, 4), np.float32)
    silent[:, 2] = 36 * np.exp(-(t / 3.0) ** 2)
    return cr.Bank(np.array([0, 1, 2]), np.array([0, 1, 0]), np.concatenate([bank.T, silent[None]]))


def test_carry_retires_a_silent_unit_until_a_probe_window_and_resumes(tmp_path) -> None:
    path, rec, bank = _binary(tmp_path)
    params = dataclasses.replace(P, window_s=2.0, whiten_s=2.0, reseed_every=0, rebuild_min_accepted=20,
                                 rebuild_min_selected=10, rel_min_lead=10, retire_min_accepted=10,
                                 retire_windows=1, retire_probe_every=3)
    W = cr.whitening_matrix(rec, params)
    bank_w = _silent_bank(bank).whitened(W, np.asarray(rec.get_property("group")).astype(int))
    out, full = tmp_path / "carry", tmp_path / "carry_full"
    cr.run_carry(path, W, bank_w, out, params=params, windows=range(0, 2), n_jobs=1, workers=1)
    cr.run_carry(path, W, bank_w, out, params=params, windows=range(0, 4), n_jobs=1, workers=1)
    cr.run_carry(path, W, bank_w, full, params=params, windows=range(0, 4), n_jobs=1, workers=1)
    matched = [np.load(out / f"bankin_w{w:02d}.npz")["matched"].tolist() for w in range(4)]
    assert matched == [[True, True, True], [True, True, False], [True, True, False], [True, True, True]]
    for w in range(4):
        a, b = np.load(out / f"spikes_w{w:02d}.npz"), np.load(full / f"spikes_w{w:02d}.npz")
        np.testing.assert_array_equal(a["frame"], b["frame"])
        np.testing.assert_array_equal(a["reason"], b["reason"])
        np.testing.assert_array_equal(np.load(out / f"bankin_w{w:02d}.npz")["matched"],
                                      np.load(full / f"bankin_w{w:02d}.npz")["matched"])
    for w in (1, 2):
        assert not (np.load(out / f"spikes_w{w:02d}.npz")["unit"] == 2).any()
    np.testing.assert_array_equal(np.load(out / "bank_w02.npz")["T"][2], bank_w.T[2])
    assert ((np.load(out / "spikes_w01.npz")["unit"] == 0) & (np.load(out / "spikes_w01.npz")["reason"] == 0)).sum() > 50


def test_gated_selection_reaches_circus_omp(tmp_path) -> None:
    path, rec, bank = _binary(tmp_path)
    params = dataclasses.replace(P, window_s=2.0, whiten_s=2.0)
    W = cr.whitening_matrix(rec, params)
    bank_w = bank.whitened(W, np.asarray(rec.get_property("group")).astype(int))
    _, wrec = cr._open(path, W)
    win = wrec.frame_slice(0, 60_000)
    sigma = np.array([cr.window_noise(wrec, g, 0, 60_000, bank_w.T[[g]], params)[0] for g in (0, 1)])
    norm = np.sqrt((bank_w.T.astype(np.float64) ** 2).sum(axis=(1, 2)))
    small = cr.Bank(bank_w.ids, bank_w.group, (bank_w.T * (4 * sigma / norm)[:, None, None]).astype(np.float32))
    bounds = cr.amplitude_bounds(small, sigma, params)
    assert (bounds[:, 0] > 0.25).all()
    gated = cr.match_window(win, small, bounds, params, n_jobs=1)
    stock = cr.match_window(win, small, bounds, dataclasses.replace(params, gated_selection=False), n_jobs=1)
    assert 0 < len(gated) < len(stock)


def test_runs_before_gated_selection_read_as_ungated_and_unretired(tmp_path) -> None:
    import json

    new = ("gated_selection", "retire_min_accepted", "retire_windows", "retire_probe_every")
    old = {k: v for k, v in P.to_dict().items() if k not in new}
    d = cr._params_dict(old)
    assert d["gated_selection"] is False and d["retire_min_accepted"] == 0
    path = tmp_path / "carry_params.json"
    path.write_text(json.dumps({"params": old, "inputs": {}}))
    with pytest.raises(ValueError, match="different parameters"):
        cr.write_run_info(path, P)
    cr.write_run_info(path, dataclasses.replace(P, gated_selection=False, retire_min_accepted=0))


def test_a_window_with_every_unit_retired_matches_nothing(tmp_path) -> None:
    path, rec, bank = _binary(tmp_path)
    params = dataclasses.replace(P, window_s=2.0, whiten_s=2.0, reseed_every=0, rebuild_min_accepted=20,
                                 rebuild_min_selected=10, rel_min_lead=10, retire_min_accepted=10**6,
                                 retire_windows=1, retire_probe_every=0)
    W = cr.whitening_matrix(rec, params)
    bank_w = bank.whitened(W, np.asarray(rec.get_property("group")).astype(int))
    out = tmp_path / "carry"
    cr.run_carry(path, W, bank_w, out, params=params, windows=range(0, 3), n_jobs=1, workers=1)
    assert np.load(out / "spikes_w00.npz")["frame"].size > 100
    for w in (1, 2):
        assert np.load(out / f"spikes_w{w:02d}.npz")["frame"].size == 0
        assert not np.load(out / f"bankin_w{w:02d}.npz")["matched"].any()
    np.testing.assert_array_equal(np.load(out / "bank_w02.npz")["T"], np.load(out / "bank_w00.npz")["T"])


def test_no_reseed_after_the_last_window(tmp_path, monkeypatch) -> None:
    path, rec, bank = _binary(tmp_path)
    params = dataclasses.replace(P, window_s=2.0, whiten_s=2.0, reseed_every=1, rebuild_min_accepted=20,
                                 rebuild_min_selected=10, rel_min_lead=10, retire_min_accepted=0)
    W = cr.whitening_matrix(rec, params)
    bank_w = bank.whitened(W, np.asarray(rec.get_property("group")).astype(int))
    starts = []

    def fake_reseed(plain, whitened, b, a, *args, **kwargs):
        starts.append(a)
        return b

    monkeypatch.setattr(cr, "reseed", fake_reseed)
    cr.run_carry(path, W, bank_w, tmp_path / "carry", params=params, n_jobs=1, workers=1)
    win = int(params.window_s * FS)
    assert rec.get_num_frames() == 4 * win
    assert starts == [1 * win, 2 * win]


def test_seed_sorts_cut_out_bad_periods(tmp_path, monkeypatch) -> None:
    import spikeinterface.sorters as ss
    import ttm.tracking as tr

    rng = np.random.default_rng(5)
    x = rng.normal(size=(60_000, 12)).astype(np.float32)
    rec = si.NumpyRecording(x, sampling_frequency=FS)
    rec.set_property("group", np.repeat([0, 1, 2], 4))
    bad = {0: [(30_000, 33_000)], 2: [(0, 60_000)]}
    np.testing.assert_array_equal(cr.clean_stretches(100, [(10, 20), (15, 30), (90, 120)]), [[0, 10], [30, 90]])
    np.testing.assert_array_equal(cr.clean_stretches(100, [(90, 120), (130, 140)]), [[0, 90]])
    assert cr.clean_stretches(100, [(0, 100)]).shape == (0, 2)
    assert np.isnan(cr.channel_noise(rec, bad, n_jobs=2)[8:]).all()
    jobs = {}

    def fake_jobs(job_list, **kwargs):
        for j in job_list:
            jobs[int(pathlib.Path(j["folder"]).name)] = j
            pathlib.Path(j["folder"]).mkdir(parents=True)

    def fake_read(folder, **kwargs):
        return si.NumpySorting.from_unit_dict([{7: np.array([100, 29_999, 30_000, 40_000])}], sampling_frequency=FS)

    monkeypatch.setattr(ss, "run_sorter_jobs", fake_jobs)
    monkeypatch.setattr(ss, "read_sorter_folder", fake_read)
    out = cr.sort_window(rec, tmp_path / "cut", P, bad_periods=bad)
    assert sorted(jobs) == [0, 1]
    np.testing.assert_array_equal(jobs[0]["recording"].get_traces(), np.r_[x[:30_000, :4], x[33_000:, :4]])
    assert jobs[1]["recording"].get_num_frames() == 60_000
    assert jobs[0]["scheme2_training_duration_sec"] == 57_000 / FS
    groups = np.asarray(out.get_property("group"))
    np.testing.assert_array_equal(out.get_unit_spike_train(out.unit_ids[groups == 0][0]), [100, 29_999, 33_000, 43_000])
    np.testing.assert_array_equal(out.get_unit_spike_train(out.unit_ids[groups == 1][0]), [100, 29_999, 30_000, 40_000])
    assert sorted(p.name for p in (tmp_path / "cut" / "clean_stretches").iterdir()) == ["0.npy", "2.npy"]
    assert not (tmp_path / "cut" / "by_group_partial").exists()
    with pytest.raises(ValueError, match="sorted with bad periods cut out"):
        cr.sort_window(rec, tmp_path / "cut", dataclasses.replace(P, seed_cut_bad_periods=False), bad_periods=bad)
    with pytest.raises(ValueError, match="other bad periods"):
        cr.sort_window(rec, tmp_path / "cut", P, bad_periods={0: [(30_000, 34_000)], 2: [(0, 60_000)]})
    (tmp_path / "old" / "by_group" / "0").mkdir(parents=True)
    with pytest.raises(ValueError, match="sorted without bad periods cut out"):
        cr.sort_window(rec, tmp_path / "old", P, bad_periods=bad)
    jobs.clear()
    assert cr.sort_window(rec, tmp_path / "none", P, bad_periods={g: [(0, 60_000)] for g in range(3)}) is None
    assert not jobs
    cr.sort_window(rec, tmp_path / "short", P, bad_periods={0: [(10_000, 60_000)], 1: [(45_000, 60_000)]})
    assert sorted(jobs) == [1, 2]

    def crash(job_list, **kwargs):
        pathlib.Path(job_list[0]["folder"]).mkdir(parents=True)
        raise RuntimeError("stopped")

    monkeypatch.setattr(ss, "run_sorter_jobs", crash)
    with pytest.raises(RuntimeError):
        cr.sort_window(rec, tmp_path / "crash", P, bad_periods=bad)
    assert not (tmp_path / "crash" / "by_group").exists()
    monkeypatch.setattr(ss, "run_sorter_jobs", fake_jobs)
    jobs.clear()
    cr.sort_window(rec, tmp_path / "crash", P, bad_periods=bad)
    assert sorted(jobs) == [0, 1]
    assert sorted(p.name for p in (tmp_path / "crash" / "by_group").iterdir()) == ["0", "1"]
    assert not (tmp_path / "crash" / "by_group_partial").exists()
    seen = []

    def fake_sort_chunk(recording, out_dir, **kwargs):
        seen.append(recording)
        s = si.NumpySorting.from_unit_dict([{0: np.array([10, 20])}], sampling_frequency=FS)
        s.set_property("group", np.array([0]))
        return s

    monkeypatch.setattr(tr, "sort_chunk", fake_sort_chunk)
    cr.sort_window(rec, tmp_path / "plain", dataclasses.replace(P, seed_cut_bad_periods=False), bad_periods=bad)
    assert seen[-1] is rec


def test_seed_and_reseed_without_a_sorted_tetrode(tmp_path, monkeypatch) -> None:
    rng = np.random.default_rng(6)
    rec = si.NumpyRecording(rng.normal(size=(60_000, 4)).astype(np.float32), sampling_frequency=FS)
    rec.set_property("group", np.zeros(4, int))
    monkeypatch.setattr(cr, "sort_window", lambda *a, **k: None)
    with pytest.raises(ValueError, match="bad throughout the seed window"):
        cr.seed_bank(rec, tmp_path / "seed", P, n_jobs=1)
    bank = cr.Bank(np.array([0]), np.array([0]), rng.normal(size=(1, 90, 4)))
    assert cr.reseed(rec, rec, bank, 0, 60_000, tmp_path / "rs", P, n_jobs=1) is bank
    one = si.NumpySorting.from_unit_dict([{5: np.arange(200) * 200 + 100}], sampling_frequency=FS)
    one.set_property("group", np.array([0]))
    monkeypatch.setattr(cr, "sort_window", lambda *a, **k: one)
    monkeypatch.setattr(cr, "_seed_noise", lambda *a, **k: None)
    monkeypatch.setattr(cr, "unit_templates", lambda *a, **k: (rng.normal(size=(1, 90, 4)), np.array([np.nan])))
    assert cr.reseed(rec, rec, bank, 0, 60_000, tmp_path / "rs", P, n_jobs=1).ids.tolist() == [0]


def test_noise_scale_multiplies_each_tetrodes_window_noise(tmp_path) -> None:
    path, rec, bank = _binary(tmp_path)
    params = dataclasses.replace(P, window_s=2.0, whiten_s=2.0, reseed_every=0, rebuild_min_accepted=20,
                                 rebuild_min_selected=10, rel_min_lead=10, retire_min_accepted=0)
    W = cr.whitening_matrix(rec, params)
    bank_w = bank.whitened(W, np.asarray(rec.get_property("group")).astype(int))
    run = {"params": params, "windows": range(2), "n_jobs": 1, "workers": 1}
    with pytest.raises(ValueError, match=r"no factor for \(window, group\) \[\(1, 1\)\]"):
        cr.run_carry(path, W, bank_w, tmp_path / "short", noise_scale={(0, 0): 1.0, (0, 1): 1.0, (1, 0): 1.0}, **run)
    assert not (tmp_path / "short" / "spikes_w00.npz").exists()
    cr.run_carry(path, W, bank_w, tmp_path / "plain", **run)
    csv = tmp_path / "scale.csv"
    csv.write_text("window,group,scale,note\n0,0,1.0,x\n0,1,1.0,x\n1,0,0.5,x\n1,1,2.0,x\n")
    cr.run_carry(path, W, bank_w, tmp_path / "scaled", noise_scale=cr.read_noise_scale(csv), **run)
    for k in ("frame", "unit", "snr", "reason"):
        np.testing.assert_array_equal(np.load(tmp_path / "plain" / "spikes_w00.npz")[k],
                                      np.load(tmp_path / "scaled" / "spikes_w00.npz")[k])
    plain, scaled = np.load(tmp_path / "plain" / "bankin_w01.npz"), np.load(tmp_path / "scaled" / "bankin_w01.npz")
    assert "sigma_window" not in plain.files
    np.testing.assert_allclose(scaled["sigma_window"], plain["sigma"])
    np.testing.assert_allclose(scaled["sigma"], plain["sigma"] * np.array([0.5, 2.0]))


def test_read_noise_scale_refuses_duplicate_and_non_positive_rows(tmp_path) -> None:
    f = tmp_path / "scale.csv"
    f.write_text("window,group,scale\n0,1,0.9\n0,1,0.8\n")
    with pytest.raises(ValueError, match="more than one row"):
        cr.read_noise_scale(f)
    f.write_text("window,group,scale\n0,1,0.9\n0,2,0\n")
    with pytest.raises(ValueError, match="not a positive number"):
        cr.read_noise_scale(f)
