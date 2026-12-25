"""``ttm-sort``: the per-tetrode carry-forward sort of one experiment (``docs/sorting_pipeline.md``).

Stages, each resumable, in ``<session>/sortings_carry/<run>/``:

  binary    bandpass (``--freq-max none``: high-pass only) and aligned median reference
            (``preprocess_for_sorting`` defaults), the manifest's subtractable ``periodicSignals``
            subtracted (``ttm.periodic_subtraction``, bursts found on the store without the removed
            channels, parameters in ``periodic_subtraction.json`` and counts per block in
            ``periodic_subtraction.csv``) unless ``--no-subtract-periodic``, rounded to int16 ADC counts
            (``quantize_int16``; ``--binary-dtype float32`` keeps float32) and written to ``binary/``,
            its wire timing to ``wire_timing.npz``
  seed      MountainSort5 on window 0 (``seed_sort/``), the starting bank ``bank0.npz``, and the
            whitening ``whitening.npz``
  noise-scale  the factors ``--slow-noise`` puts on the carry's window noise (``noise_scale.csv``), from
            the starting bank's templates over the whole recording (``ttm.slow_noise``)
  carry     the windows (``carry/spikes_wNN.npz``, ``bank_wNN.npz``), re-seed sorts in ``reseed_sorts/``
  readmit   admission replayed on a finished carry's saved fits with the pulse rule's current
            parameters and the carry's own pulse table and bad periods (``ttm.carry.readmit_carry``);
            not part of ``all``, run ``export`` after it
  export    the accepted spikes as a sorting in ``sorting/``
  analyzer  noise levels (``noise_levels.csv``), the multi-unit events (``multi_unit/``, cutoffs in
            ``multi_unit/cutoffs.csv``) and the carry's refractory-rejected fits in them, the sorting
            with one multi-unit unit per tetrode
            (``sorting_mua/``), the all-spike PC metrics (``pc_metrics.csv``) and the SortingAnalyzer
            (``analyzer.zarr``); ``analyzer_params.json`` records its parameters (``ttm.analyzer``).
            With the manifest's ``periodicSignals``, each unit's lock to them goes to
            ``periodic_locks.csv`` (parameters in ``periodic_params.json``) and to the analyzer's unit
            properties ``is_periodic`` and ``lock_<name>`` (``ttm.periodic``), unless ``--no-periodic``
  periodic  the same locks for a finished run, added to its analyzer if it has one; not part of
            ``all``
  all       binary, seed, carry, export and analyzer in order, with noise-scale before carry under
            ``--slow-noise``

``carry_params.json`` records the parameters, inputs and package versions. Bad periods are read from
the experiment's ``bad_periods/bad_periods.csv`` when it exists (``ttm-bad-periods``). The manifest's
``badChannels`` and every channel of its ``badTetrodes`` are removed before the reference and are not
sorted (also from a ``--binary`` that holds them), unless ``--keep-bad-channels``. Laser pulses are
read from ``--pulses`` (CSV with ``onset_s`` and ``offset_s`` in session seconds). With a pulse table,
spikes from each onset to ``--pulse-exclude-post-ms`` after the offset stay out of the relative
floor's reference and the template updates, and sustained responders' fits from onset to
``--pulse-relax-post-ms`` after the offset are admitted under the pulse rule, unless
``--no-pulse-relax``. Without a pulse table, neither applies. Fits with a matched amplitude over 10
times the template are scored, admitted and subtracted at 1 (``CarryParams.amp_guard``), unless
``--no-amp-guard``. circus-omp selects templates only within their amplitude bounds
(``CarryParams.gated_selection``), unless ``--no-gated-selection``, and units that accept almost nothing
are left out of the matching until a probe window (``CarryParams.retire_min_accepted``), unless
``--no-retire``; both are off in runs before 2026-12-03. The seed and re-seed sorts detect at 4.5 and
keep units of template snr 4.5 or more (``--detect-threshold``, ``--seed-min-snr``; 5.5 and 5.0 in runs
before 2026-12-07). With ``--slow-noise``, the carry's noise per window and tetrode is moved to a level
that changes over hours, by the factors of the noise-scale stage; ``--noise-scale`` reads the factors
from a CSV instead. Without either, each window's own noise is used.

Example: ttm-sort all --subject TTM-003 --experiment TTM-003-48H --pulses PULSES.csv
         ttm-sort all --subject TTM-003 --experiment TTM-003-48H-2 --pulses PULSES.csv --no-pulse-relax
         ttm-sort analyzer --subject TTM-003 --experiment TTM-003-48H --n-jobs 48
"""

from __future__ import annotations

import argparse
import dataclasses
import pathlib
import time

import numpy as np

from ttm.cli._common import add_experiment_args, experiment_from_args, line_buffered


def _freq_max(v: str) -> float | None:
    return None if v.lower() == "none" else float(v)


def _windows(spec: str | None):
    if spec is None:
        return None
    lo, hi = (int(v) for v in spec.split("-"))
    return range(lo, hi + 1)


def main(argv: list[str] | None = None) -> None:
    line_buffered()
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("stage", choices=["binary", "seed", "noise-scale", "carry", "readmit", "export", "analyzer",
                                      "periodic", "all"])
    add_experiment_args(ap)
    ap.add_argument("--run", default="main", help="run directory name under <session>/sortings_carry/")
    ap.add_argument("--binary", default=None, help="an existing preprocessed binary to sort instead of binary/")
    ap.add_argument("--pulses", default=None, help="CSV of laser pulses (onset_s, offset_s)")
    ap.add_argument("--no-pulse-relax", action="store_true",
                    help="keep pulse times out of the floor and template updates, without the pulse rule")
    ap.add_argument("--no-amp-guard", action="store_true",
                    help="score, admit and rebuild at the matched amplitudes, however large (no amplitude guard)")
    ap.add_argument("--no-gated-selection", action="store_true",
                    help="let circus-omp select templates under their lower amplitude bound, as before 2026-12-03")
    ap.add_argument("--no-retire", action="store_true",
                    help="match every unit in every window, as before 2026-12-03")
    ap.add_argument("--detect-threshold", type=float, default=None,
                    help="MountainSort5's detection threshold in the seed and re-seed sorts "
                         "(default: CarryParams; 5.5 before 2026-12-07)")
    ap.add_argument("--seed-min-snr", type=float, default=None,
                    help="template snr a seed or re-seed unit needs (default: CarryParams; 5.0 before 2026-12-07)")
    ap.add_argument("--pulse-relax-post-ms", type=float, default=None,
                    help="end of the pulse rule's span after each offset (default: CarryParams)")
    ap.add_argument("--pulse-exclude-post-ms", type=float, default=None,
                    help="end of the excluded span after each offset (default: CarryParams)")
    ap.add_argument("--sustained-start-ms", type=float, default=None,
                    help="start of the sustained-response count after each onset (default: CarryParams)")
    ap.add_argument("--bad-periods", default=None, help="bad-period table (default: the experiment's)")
    ap.add_argument("--no-bad-periods", action="store_true", help="sort without a bad-period table")
    ap.add_argument("--bank", default=None,
                    help="starting bank (plain templates, made on the same channels) instead of bank0.npz")
    ap.add_argument("--whitening", default=None, help="whitening npz (key W) instead of whitening.npz")
    ap.add_argument("--reseed-sorts", default=None, help="directory of re-seed sorts instead of reseed_sorts/")
    ap.add_argument("--windows", default=None, help="carry only windows A-B (inclusive)")
    scale = ap.add_mutually_exclusive_group()
    scale.add_argument("--slow-noise", action="store_true",
                       help="carry with the noise-scale stage's factors on each unit's window noise, "
                            "making them first if the run has none")
    scale.add_argument("--noise-scale", default=None,
                       help="CSV (window, group, scale) of factors on each unit's window noise in the carry")
    ap.add_argument("--binary-dtype", choices=["int16", "float32"], default="int16",
                    help="sample type of the binary stage's output")
    ap.add_argument("--freq-max", type=_freq_max, default=6000.0,
                    help="low-pass edge of the binary stage's filter in Hz, or none for the 300 Hz high-pass only")
    ap.add_argument("--method", default=None,
                    help="the carry's template matcher, a key of SpikeInterface's matching_methods "
                         "(default: CarryParams)")
    ap.add_argument("--keep-bad-channels", action="store_true",
                    help="keep the manifest's badChannels and badTetrodes in the reference and the sort")
    ap.add_argument("--n-jobs", type=int, default=16)
    ap.add_argument("--workers", type=int, default=8)
    ap.add_argument("--no-periodic", action="store_true",
                    help="leave out the units' locks to the manifest's periodicSignals in the analyzer stage")
    ap.add_argument("--no-subtract-periodic", action="store_true",
                    help="leave the manifest's periodicSignals in the binary stage's output")
    ap.add_argument("--analyzer-workers", type=int, default=24,
                    help="processes for the multi-unit windows and noise levels (one window in memory each)")
    ap.add_argument("--keep-pc-projections", action="store_true",
                    help="keep the all-spike PC projections (analyzer_work/all_pcs.npy)")
    a = ap.parse_args(argv)

    import spikeinterface as si

    from ttm import carry as cr
    from ttm.sorting import bad_channel_ids

    exp = experiment_from_args(a)
    store = si.read_zarr(str(exp.store_path()))
    drop = [] if a.keep_bad_channels else bad_channel_ids(store, exp.badChannels, exp.badTetrodes)
    cr.log(f"bad channels left out: {[str(c) for c in drop] or 'none'}")
    run_dir = exp.sorting_dir(a.run, subdir="sortings_carry")
    run_dir.mkdir(parents=True, exist_ok=True)
    over = {"pulse_relax": False} if a.no_pulse_relax else {}
    if a.no_amp_guard:
        over["amp_guard"] = None
    if a.no_gated_selection:
        over["gated_selection"] = False
    if a.no_retire:
        over["retire_min_accepted"] = 0
    for key in ("pulse_relax_post_ms", "pulse_exclude_post_ms", "sustained_start_ms", "method",
                "detect_threshold", "seed_min_snr"):
        if getattr(a, key) is not None:
            over[key] = getattr(a, key)
    params = dataclasses.replace(cr.CarryParams(), **over)
    binary = pathlib.Path(a.binary) if a.binary else run_dir / "binary"
    bad_path = None if a.no_bad_periods else (pathlib.Path(a.bad_periods) if a.bad_periods
                                               else exp.bad_periods_dir / "bad_periods.csv")
    if bad_path is not None and not bad_path.exists():
        if a.bad_periods:
            raise FileNotFoundError(bad_path)
        bad_path = None
    whitening = pathlib.Path(a.whitening) if a.whitening else run_dir / "whitening.npz"
    bank_path = pathlib.Path(a.bank) if a.bank else run_dir / "bank0.npz"
    if a.stage == "readmit":
        import json

        recorded = json.loads((run_dir / "carry_params.json").read_text())["inputs"]
        for name, given in (("pulses", a.pulses), ("bad_periods", bad_path)):
            if str(given) != recorded[name] and not (name == "pulses" and given is None):
                raise ValueError(f"--{name.replace('_', '-')} {given} differs from the carry's {recorded[name]}")
        diff = cr.record_readmit(run_dir / "carry_params.json", params)
        cr.log(f"readmit with {diff or 'no change'}")
    stages = ["binary", "seed", "carry", "export", "analyzer"] if a.stage == "all" else [a.stage]
    if a.slow_noise and "carry" in stages:
        stages.insert(stages.index("carry"), "noise-scale")
    noise_scale = run_dir / "noise_scale.csv" if a.slow_noise else a.noise_scale
    subtract = [] if a.no_subtract_periodic else [s for s in _periodic_signals(exp) if s.subtractable]
    if a.stage != "readmit" and set(stages) & {"binary", "seed", "carry"}:
        cr.write_run_info(run_dir / "carry_params.json", params, store=exp.store_path(), binary=binary,
                          dropped_channels=[str(c) for c in drop],
                          binary_dtype=a.binary_dtype if not a.binary else "as given",
                          freq_max=a.freq_max if not a.binary else "as given",
                          periodic_subtraction=(", ".join(s.name for s in subtract) or "none") if not a.binary
                          else "as given",
                          bad_periods=bad_path, pulses=a.pulses, bank=bank_path, whitening=whitening,
                          reseed_sorts=a.reseed_sorts or run_dir / "reseed_sorts",
                          **({"noise_scale": noise_scale} if noise_scale else {}))

    if "binary" in stages and not (binary / "binary.json").exists():
        from ttm.sorting import estimate_recording_wire_timing, preprocess_for_sorting, quantize_int16

        store.reset_times()
        raw = store.remove_channels(drop) if drop else store
        t0 = time.time()
        timing = estimate_recording_wire_timing(raw)
        np.savez(run_dir / "wire_timing.npz", **timing, channel_ids=np.asarray(raw.channel_ids).astype(str))
        cr.log(f"wire timing in {(time.time() - t0) / 60:.1f} min; windows filled from a neighbour: "
               f"{np.flatnonzero(timing['filled']).tolist()}")
        pp = preprocess_for_sorting(raw, wire_timing=timing, freq_max=a.freq_max)
        chunks = {"n_jobs": 64, "chunk_duration": "1s"}
        if subtract:
            pp, chunks = _subtract_periodic(pp, raw, subtract, run_dir, bad_path)
        if a.binary_dtype == "int16":
            pp = quantize_int16(pp)
        t0 = time.time()
        pp.save(format="binary", folder=str(binary), dtype=a.binary_dtype, progress_bar=False, overwrite=True,
                **chunks)
        cr.log(f"{a.binary_dtype} binary in {(time.time() - t0) / 60:.1f} min -> {binary}")
        if subtract:
            from ttm.periodic_subtraction import STATS_FILENAME, collect_stats

            df = collect_stats(run_dir / "periodic_subtraction_blocks", run_dir / STATS_FILENAME)
            cr.log(f"periodic subtraction over {len(df)} blocks -> {STATS_FILENAME}")
            for s in subtract:
                kept = df.get(f"{s.name}_channels_kept", df.get(f"{s.name}_tetrodes_kept"))
                if f"{s.name}_found" in df:
                    found, done = df[f"{s.name}_found"], df[f"{s.name}_subtracted"]
                    cr.log(f"{s.name}: {int(found.sum())} bursts found, {int(done.sum())} subtracted")
                    if (empty := int(((found > 0) & (done == 0)).sum())):
                        cr.log(f"WARNING {s.name}: {empty} blocks with bursts found and none subtracted")
                if kept is not None and (left := int((kept > 0).sum())):
                    cr.log(f"{s.name}: {left} blocks left some {'channels' if s.period_samples else 'tetrodes'} "
                           f"as they were (too few cycles or bursts outside bad periods)")

    if "seed" in stages:
        rec = cr.open_sorting_recording(binary, drop)
        if not whitening.exists():
            np.savez(whitening, W=cr.whitening_matrix(rec, params))
            cr.log(f"whitening -> {whitening}")
        if not bank_path.exists():
            bad = cr.read_bad_periods(bad_path, rec.get_sampling_frequency()) if bad_path is not None else {}
            cr.seed_bank(rec, run_dir / "seed_sort", params, bad_periods=bad).save(bank_path)
            cr.log(f"seed bank -> {bank_path}")

    if {"noise-scale", "carry"} & set(stages):
        rec = cr.open_sorting_recording(binary, drop)
        W = np.load(whitening)["W"]
        groups = np.asarray(rec.get_property("group")).astype(int)
        bank = cr.Bank.load(bank_path).whitened(W, groups)
        fs = rec.get_sampling_frequency()
        bad = cr.read_bad_periods(bad_path, fs) if bad_path is not None else {}

    if "noise-scale" in stages:
        from ttm.slow_noise import make_noise_scale

        make_noise_scale(run_dir, binary, W, bank, bad_periods=bad, carry_params=params, drop_channel_ids=drop,
                         n_jobs=a.n_jobs, inputs={"binary": binary, "bank": bank_path, "whitening": whitening,
                                                  "bad_periods": bad_path, "dropped_channels": [str(c) for c in drop]})

    if "carry" in stages:
        pulses = cr.read_pulses(a.pulses, fs) if a.pulses else None
        cr.log(f"carry {len(bank.ids)} units; pulses {0 if pulses is None else pulses[0].size}; "
               f"bad periods {'none' if bad_path is None else bad_path}")
        cr.run_carry(binary, W, bank, run_dir / "carry", params=params, windows=_windows(a.windows), pulses=pulses,
                     bad_periods=bad, reseed_dir=a.reseed_sorts or run_dir / "reseed_sorts", drop_channel_ids=drop,
                     noise_scale=cr.read_noise_scale(noise_scale) if noise_scale else None, n_jobs=a.n_jobs,
                     workers=a.workers)
        if noise_scale:
            cr.record_input(run_dir / "carry_params.json", "noise_scale", noise_scale)

    if "readmit" in stages:
        rec = cr.open_sorting_recording(binary, drop)
        fs = rec.get_sampling_frequency()
        pulses = cr.read_pulses(recorded["pulses"], fs) if recorded["pulses"] != "None" else None
        bad = cr.read_bad_periods(recorded["bad_periods"], fs) if recorded["bad_periods"] != "None" else {}
        cr.readmit_carry(run_dir / "carry", params, fs=fs, n_frames=rec.get_num_frames(), pulses=pulses,
                         bad_periods=bad)

    if "export" in stages:
        rec = si.load(binary)
        cr.export_sorting(run_dir / "carry", run_dir / "sorting", rec.get_sampling_frequency())

    if "analyzer" in stages:
        _analyzer_stage(a, exp, run_dir, binary, drop, bad_path)
    if "periodic" in stages:
        _periodic_stage(exp, run_dir)


def _subtract_periodic(pp, raw, signals: list, run_dir: pathlib.Path, bad_path):
    """``pp`` with ``signals`` subtracted, and the save's chunking: one block per chunk."""
    import json

    from ttm import carry as cr
    from ttm.periodic_subtraction import PeriodicSubtractionRecording, SubtractionParams

    params = SubtractionParams()
    fs = pp.get_sampling_frequency()
    bad = cr.read_bad_periods(bad_path, fs) if bad_path is not None else {}
    sub = PeriodicSubtractionRecording(pp, raw, signals, bad_periods=bad, params=params,
                                       stats_dir=run_dir / "periodic_subtraction_blocks")
    (run_dir / "periodic_subtraction.json").write_text(json.dumps(
        {"signals": [dataclasses.asdict(s) for s in signals], "params": params.to_dict(),
         "block_frames": sub.block_frames, "detection": "the store without the removed channels",
         "bad_periods": None if bad_path is None else str(bad_path)}, indent=2) + "\n")
    cr.log(f"subtracting {[s.name for s in signals]} in blocks of {sub.block_frames / fs:.0f} s")
    return sub, {"n_jobs": 64, "chunk_size": sub.block_frames}


def _periodic_signals(exp) -> list:
    from ttm.periodic import PeriodicSignal

    return [PeriodicSignal.from_manifest(e) for e in exp.periodicSignals]


def _periodic_locks(exp, run_dir: pathlib.Path, sorting, sorting_path):
    from ttm import carry as cr
    from ttm import periodic as pr

    signals = _periodic_signals(exp)
    params = pr.PeriodicParams()
    t0 = time.time()
    locks = pr.periodic_locks(sorting, signals, params)
    out = pr.write_locks(run_dir, locks, signals, params, sorting=sorting_path, manifest=exp.manifest_path)
    flagged = locks.index[locks["is_periodic"]].tolist()
    cr.log(f"periodic locks in {time.time() - t0:.0f} s -> {out}; periodic units: {flagged or 'none'}")
    return locks, signals


def _periodic_stage(exp, run_dir: pathlib.Path) -> None:
    import spikeinterface as si

    from ttm import carry as cr
    from ttm.periodic import unit_properties

    if not exp.periodicSignals:
        raise ValueError(f"{exp.manifest_path} lists no periodicSignals")
    sorting_path = run_dir / "sorting_mua" if (run_dir / "sorting_mua").exists() else run_dir / "sorting"
    locks, signals = _periodic_locks(exp, run_dir, si.load(sorting_path), sorting_path)
    folder = run_dir / "analyzer.zarr"
    if not folder.exists():
        return
    az = si.load_sorting_analyzer(folder, load_extensions=False)
    if list(az.unit_ids) != list(locks.index):
        raise ValueError(f"{folder} has other units than {sorting_path}")
    for key, values in unit_properties(locks, signals).items():
        az.set_sorting_property(key, values, save=True)
    cr.log(f"unit properties {list(unit_properties(locks, signals))} added to {folder}")


def _analyzer_stage(a, exp, run_dir: pathlib.Path, binary: pathlib.Path, drop: list, bad_path) -> None:
    import pandas as pd
    import spikeinterface as si

    from ttm import analyzer as an
    from ttm import carry as cr

    params = an.AnalyzerParams()
    folder = run_dir / "analyzer.zarr"
    if (folder / "extensions" / "quality_metrics").exists():
        cr.log(f"analyzer exists: {folder}")
        return
    if folder.exists():
        raise FileExistsError(f"{folder} exists without quality metrics (an interrupted build); remove it to rebuild")
    rec = cr.open_sorting_recording(binary, drop)
    fs = rec.get_sampling_frequency()
    bad = cr.read_bad_periods(bad_path, fs) if bad_path is not None else {}
    sorting_path = run_dir / "sorting"
    an.write_params(run_dir / "analyzer_params.json", params, binary=binary, sorting=sorting_path,
                    bad_periods=bad_path, dropped_channels=[str(c) for c in drop])

    noise_csv = run_dir / "noise_levels.csv"
    table = pd.read_csv(noise_csv) if noise_csv.exists() else None
    if table is not None and list(table["channel"].astype(str)) != [str(c) for c in rec.channel_ids]:
        raise ValueError(f"{noise_csv} is for other channels")
    if table is not None and "std_uv" not in table:
        cr.log(f"{noise_csv} has no chunk standard deviations; measuring the noise levels again")
        table = None
    if table is None:
        t0 = time.time()
        _, table = an.chunk_noise_levels(binary, bad, params, drop_channel_ids=drop, workers=a.analyzer_workers)
        table.to_csv(noise_csv, index=False)
        cr.log(f"noise levels in {time.time() - t0:.0f} s -> {noise_csv}")
    noise = table["noise_counts"].to_numpy()

    mua_dir = run_dir / "multi_unit"
    an.run_multi_unit(binary, sorting_path, noise, bad, mua_dir, params, drop_channel_ids=drop,
                      workers=a.analyzer_workers)
    rejects = an.refractory_rejects(run_dir / "carry") if params.mua_refractory else None
    events, cutoffs = an.multi_unit_events(mua_dir, params, rejects=rejects, fs=fs)
    cutoffs.to_csv(mua_dir / "cutoffs.csv", index=False)
    cr.log("multi-unit cutoffs:\n" + cutoffs.round(3).to_string(index=False))
    sorting = an.with_multi_unit(si.load(sorting_path), events)
    sorting.save(folder=run_dir / "sorting_mua", overwrite=True)
    sorting = si.load(run_dir / "sorting_mua")
    periods = an.unit_periods(sorting, rec.get_num_frames(), bad)
    if exp.periodicSignals and not a.no_periodic:
        from ttm.periodic import unit_properties

        locks, signals = _periodic_locks(exp, run_dir, sorting, run_dir / "sorting_mua")
        for key, values in unit_properties(locks.reindex(sorting.unit_ids), signals).items():
            sorting.set_property(key, values)

    pc_csv = run_dir / "pc_metrics.csv"
    counts = pd.Series(sorting.count_num_spikes_per_unit(outputs="dict"), name="num_spikes")
    if pc_csv.exists():
        pc = pd.read_csv(pc_csv).set_index("unit_id")
        if "num_spikes" not in pc or not pc["num_spikes"].reindex(counts.index).equals(counts.astype(pc["num_spikes"].dtype)):
            raise ValueError(f"{pc_csv} is for other spike counts than {run_dir / 'sorting_mua'}; remove it")
    else:
        t0 = time.time()
        pc = an.all_spike_pc_metrics(sorting, rec, run_dir / "analyzer_work", params, n_jobs=a.n_jobs,
                                     keep_projections=a.keep_pc_projections)
        pc["num_spikes"] = counts.reindex(pc.index).to_numpy()
        pc.to_csv(pc_csv)
        cr.log(f"all-spike PC metrics in {(time.time() - t0) / 60:.1f} min -> {pc_csv}")

    t0 = time.time()
    an.build_analyzer(sorting, rec, folder, table["noise_uv"].to_numpy(), periods, pc, params,
                      noise_std_uv=table["std_uv"].to_numpy(), n_jobs=a.n_jobs)
    cr.log(f"analyzer in {(time.time() - t0) / 60:.1f} min -> {folder}")


if __name__ == "__main__":
    main()
