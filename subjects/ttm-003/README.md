---
title: Subject TTM-003
updated: 2026-12-25
---

# TTM-003

16-tetrode Open Ephys subject with an optic fibre for optogenetic
stimulation. Raw acquisitions: `/Volumes/tetrode/TTM3/<session>/`.

| Experiment | Session | What it is |
|---|---|---|
| `TTM-003-OPTO1` | `2026-10-16_14-06-44` | 32 min, seven laser trains |
| `TTM-003-OPTO2` | `2026-10-16_14-44-22` | 20.6 min, five laser trains |
| `TTM-003-48H` | `2026-10-20_09-02-12` | 47.98 h, 44 laser trains: 20 blocks every 2 h from 8.15 h, four earlier blocks, manual tests near 8 h |
| `TTM-003-48H-2` | `2026-11-03_09-01-38` | 47.97 h, 145 laser trains of 20 pulses, one every 20 min |
| `TTM-003-SD1` | `2026-11-07_09-29-59` | 5.03 h during a sleep deprivation, 480 laser pulses and 480 shams in its first and last hour |

## Hypnograms

TTM-003-48H and TTM-003-48H-2 were scored by hand in `ttm-loupe`. The
originals are in the raw acquisitions' folders,
`/Volumes/tetrode/TTM3/2026-10-20_09-02-12/48H-Hypnogram-YawenYang.csv`
and `/Volumes/tetrode/TTM3/2026-11-03_09-01-38/48H-2-Hypnogram-YawenYang.csv`;
read-only copies are in `TTM-003/<experiment>/hypnograms/` under
`data_root`. Each row is a bout: `start_s`, `label`, `end_s`, `note`, in
seconds from the recording's first sample. TTM-003-48H's labels are
NREM, REM and Wake, with 157 s unscored at 138,465 s. TTM-003-48H-2's
add one bout labelled AWK (20 s) and 21 labelled MA (0.5 to 2.8 s), with
69 s unscored. In both, the first bout starts about 0.2 s before the
recording and the last ends up to 8 s after it.

## The 48 h recording

`/Volumes/tetrode/TTM3/2026-10-20_09-02-12/Record Node 102/experiment1/recording1/`,
one experiment and one recording, 671 GB, finished the morning of
2026-10-22. `continuous.dat` is 663,292,502,656 bytes, which is 47.98 h at
64 channels, 30 kHz, int16. Software Time 1792504932633 ms is 2026-10-20
14:02:12 UTC, 09:02:12 America/Chicago. Streams: `acquisition_board`
(64 channels, 0.195 uV per bit), `memory_usage` (1 channel, 100 Hz),
`IMU_port_A` (18 channels, 100 Hz). Events: `acquisition_board/TTL` and
`MessageCenter`.

Its `structure.oebin` has all 64 headstage channel names blank, the
Acquisition Board plugin bug in
`docs/developer_notes/openephys_blank_channel_names.md`; the two October
16 sessions were repaired on 2026-10-21 and this one on 2026-10-23. On
2026-10-22, before that repair, it was converted (blosc-zstd) from a
symlink mirror with a repaired copy of the oebin (`docs/SETUP.md`,
tononi-2), removed on 2026-10-23; the session directory lives on
`/ssd-raid0` behind a symlink under `data_root`. The manifest `TTM-003-48H` has lights on at 08:53 and
off at 20:53 (09:00 and 21:00 until 2026-11-05) and sleep deprivation with novel objects from 09:00 to
14:00 on 2026-10-21 (the 23.5 h to 29.5 h stretch of continuous high EMG
on `figures/emg_methods_vs_swa_full.png` is that period plus whatever
spontaneous wake surrounds it); its bad channel is CH22 (TT15, the 400 Hz comb at 80 to
260 times its flanks), from `channel_qc.py` on this recording, which also
found TT14 and CH2, bad on October 16, to be ordinary quiet channels
here, and the spike-band noise of every channel two and a half times
higher at 7.4 h, 25.8 h and from 37 h to the end than in the quiet
windows (`figures/channel_qc.png`). The expected protocol (`stimulation_log.toml`)
was pattern A (200 ms on, 1 pulse/s) at laser level 4.5 (9.8 mW), 60
pulses per train, one train every 2 h; the level was set in error for
4.2 (4.2 mW), `optogenetic_stimulation.md`. There is no train-by-train hand
log, so the block times and measured parameters come from the TTL,
`results/stimulation_blocks_2026-10-20_09-02-12.csv` (`stim_trains.py`,
`as_expected` column). All 1,584 real pulses are pattern A (207 ms at
0.995 Hz). Blocks 1 to 4 (58 pulses each) fall at 0.45, 1.98, 4.33 and
5.96 h; TTL trains 5 to 23 between 7.69 and 8.09 h are single pulses and
runs of 3 to 5 with one 483 ms pulse and one 164 s high interval, during
which the laser was not connected to the animal (`delivered` is False for
them); trains 24 to 44 (60 pulses each) start at 8.12 h and then every
2.000 h from 8.15 h to 46.15 h, the 21 trains that match the plan. Train
24 at 17:09:28 did not reach the animal either: in `opto_blocks.py` its
evoked spike-band response is 8 uV against 50 to 80 for every delivered
block, its slow potential a fifth of block 25's, and TT6, TT8 and TT12
show no suppression; the experimenter's fifth train is train 25 at 17:11.
So 24 trains were delivered: four of 58 pulses in the first 6 h and
twenty of 60 pulses every 2 h from 8.15 h to 46.15 h. The plan for it is
`docs/plans/2026-10-22_ttm003_48h_sorting_plan.md`.

The derived products of the pipeline exist as of 2026-10-22 (the store
converted in 54 min at 1.74 to 1, 381 GB; `experiment_params.json`; the
625 Hz LFP and 125 Hz tetrode leads, built with `--gap-tolerance-ms 1e8`
because the store's time vector then carried three single-sample
timestamp glitches, `docs/developer_notes/openephys_timestamp_glitches.md`,
and checked to have clean time vectors; the three samples were patched in
the store on 2026-10-23; `delta.idelta.zarr`, `stft_bandpowers.zarr`,
`synthetic_emg_methods.zarr` and the `swa_*` and `emg_*` figures). The
SWA figures predate the schedule in the manifest and do not draw the
light/dark cycle or the deprivation.

`synthetic_emg_methods.zarr`, its copy in `viz_bundle/` and the `emg_*`
figures were remade on 2026-11-09 from the first channels of TT5, TT8 and
TT12 (CH63, CH39, CH1, the manifest's `emgTetrodes`) in place of TT1, TT8
and TT16 (CH40, CH39, CH26). Of the two estimates `ttm-emg` writes
(`docs/pipeline.md`), the new per-window estimate correlates with the
October one at r = 0.993 over the session and the global estimate at
0.997 (r over the 20 Hz samples, unsmoothed), and the per-window
estimate's 5th and 95th percentiles move from 0.43 and 0.98 to 0.11 and
0.95. In the two spans where the even-channel tetrodes fail together
(2287 to 2700 s and 96900 to 97560 s,
`docs/developer_notes/bad_periods.md`) the October per-window estimate
has a median of 0.97 in each span and interquartile ranges of 0.009 and
0.015, against medians of 0.93 and 0.94 and interquartile ranges of
0.021 and 0.025 from the new store (`scripts/emg_store_compare.py`,
`results/emg_store_compare_TTM-003-48H_*.csv`). Against the same
estimate recomputed on 14 sampled windows of 10 to 15 min
(`scripts/emg_tetrode_sets.py`, the comparison that led to the choice),
the new store's per-window values correlate at r = 0.9998 or more in
each window; the largest absolute difference is 0.31, where the October
store's is 0.19 against its own recomputation.

`viz_bundle/` was rebuilt on 2026-11-09 with `ttm-viz-bundle
--sortings-subdir sortings_carry --sorting main --sorting-folder sorting
--overwrite`: its `spikes.parquet` now holds the 147.31 M spikes of the
60 units in `main/sorting` (multi-unit units are in `main/sorting_mua`
and not in the bundle). The 2026-11-04 bundle's came from the run that
is now `main_noguard` (138.68 M spikes, 61 units). On 2026-12-07 the
run the bundle was rebuilt from was renamed `main_t55s50`, and `main`
became the run with the seed at 4.5, check before picking and
retirement. The same day `spikes.parquet` was removed and the same
command run without `--overwrite`, so the EMG, IMU and LFP stores were
kept and the spikes are the new `main`'s: 142.76 M spikes of 111 units
on all 16 tetrodes. On 2026-12-08 `spikes.parquet` was rebuilt the same
way, leaving out the 13 units `ttm-sort periodic` flags as locked to the
clock cycle or the bursts: 113.24 M spikes of 98 units.

On 2026-12-09 the runs `main_noguard`, `main_t55s50` and `t45s45` were
deleted from `sortings_carry/`, and `sortings_seed42_pcafix/` with them
(the two 48 h float32 binaries, `mp_baseline/` and `mp_aligned/`, the
carry bake-off's hybrids and arms, and the earlier sorts). Their
findings are in `investigations/`; the scripts here that read them no
longer run on this recording.

On 2026-12-10 `sortings_carry/main` was renamed `main_nosub`, and `main`
became the run sorted with the periodic signals subtracted in the binary
stage (the `ttm-sort` default since 2026-12-08; its binary was written
at 16497af, whose library differs from 615b25c's only in a module
docstring) and the same pulse table: 129.61 M spikes in 102 units on all
16 tetrodes, and 118 units with the 16 multi-unit units (6.66 M events).
Its comparison with `main_nosub` is in
`investigations/periodic-signals/README.md`. The paths recorded in both
runs were rewritten to their new names, so each run's analyzer reads its
own binary. The same day `spikes.parquet` was rebuilt from the new
`main` as on 2026-12-08, leaving out the 10 units `ttm-sort periodic`
flags: 113.05 M spikes of 92 units. The investigation runs `seedrep`,
`dither_control_6h` and `cleaned_6h`, on `/nvme` and linked from
`sortings_carry/`, were deleted; their results are in that README.

`sortings_carry/dither_full`, a sort of `main/binary` with 1 count added
to or taken from 0.25 of its samples as they were read, was run on
2026-12-10 and 11 as a replicate of the whole session and deleted on
2026-12-11 after its comparisons with `main` and `main_nosub` were
written (`investigations/periodic-signals/README.md`).

On 2026-12-17 `sortings_carry/main` was renamed `main_pre_2026-12-16`,
for the day the re-sorts at f92c627 began. `ttm-sort` at f92c627 cuts
bad periods out of the seed and re-seed sorts and takes each unit's
template from all its spikes in the window (`docs/sorting_pipeline.md`,
steps 4 and 6). The new `main` is its sort of `main_pre_2026-12-16`'s
binary (its `binary/` is a hard link to that file): 58 seed units and 44
from re-seeds, 130.41 M spikes in 102 units on all 16 tetrodes, and 118
units with the 16 multi-unit units (6.64 M events). Its comparison with
`main_pre_2026-12-16` is in
`investigations/seed-template-sampling/README.md`. The paths recorded in
both runs were rewritten to their new names. The same day
`spikes.parquet` was rebuilt from the new `main` as on 2026-12-08,
leaving out the 12 units `ttm-sort periodic` flags: 113.31 M spikes of
90 units.

`ttm-imu` (`docs/pipeline.md`, step 6) ran on 2026-11-11 on this
recording and on TTM-003-48H-2, TTM-003-OPTO1, TTM-003-OPTO2 and
TTM-003-SD1, writing each session's `<session>.imu.zarr`, each
experiment's `imu_movement.zarr` and the `imu_*` figures; the two OPTO
figures have no EMG or SWA panels, since those recordings have neither
store. In all five the IMU's sample counter runs at 100 Hz against its
timestamps to within 5 parts in 10^8, every timestamp lies between 1.05
ms before and 4.31 ms after the counter's line, and the counter has no
gaps. From 2.8% (TTM-003-SD1) to 4.9% (TTM-003-48H-2) of the quaternion
samples repeat the previous one (`docs/developer_notes/imu.md`). The viz
bundles of this recording and of TTM-003-48H-2 gained
`imu_movement.zarr` from `ttm-viz-bundle --sortings-subdir
sortings_carry --sorting main --sorting-folder sorting`, the arguments
each was built with, without `--overwrite`. TTM-003-SD1 had no bundle;
one was built the same way on 2026-11-11 (186 MB, the 11,122,108 spikes
of its 39 sorted units).

The June TTM-001 production pipeline ran unchanged on it as the baseline
(`mp_baseline.py`, 2026-10-22 to 23, 12.4 h in all: materialise 0.77 h
for the 1.33 TB binary, seed and carry-forward 6.8 h, peaks 0.07 h,
merge, residual capture, multi-unit bucket and scoreboard 2.9 h at 37 GB
peak memory, analyzer 1.9 h; `results/mp_baseline_TTM-003-48H_timing.json`).
The seed window gave 55 units, 45 after the confidence and dedup cuts;
re-seeding every 6 h added 43 more for 88 tracked units; the merge took
them to 84, which with 16 per-tetrode multi-unit units is the 100-unit
`assembled_prod`. The scoreboard
(`results/mp_baseline_TTM-003-48H_scoreboard.json`) gives the single
units 77.8 % of the events at 10 MAD or more and 52.5 % overall (86.1 and
59.0 % with the multi-unit units), a spike-weighted full-window
assignment purity of 0.953 (0.826 in the tight window) with 4 of 79
scored units flagged, and 14 CCG-duplicate pairs against 115 distinct
among 227 same-tetrode pairs. The per-block tagged-cell checks and the
candidate comparison are in `docs/reports/`; the staged pipeline (the
June stages plus small-spike capture for units that answer the light,
`mp_staged.py`, 2026-10-23) and its comparison with both are in
`docs/reports/2026-10-23_ttm003_48h_staged_pipeline.md`.

Per-block checks before any sort (`opto_blocks.py --include-undelivered`,
`results/opto_blocks_TTM-003-48H.{csv,json}`, `figures/blocks/`,
`figures/opto_blocks_summary.png`, 2026-10-22): the light-edge amplitude
of the 300 to 6000 Hz pulse-triggered average is 3 to 20 uV in the median
channel and 7 to 27 uV in the largest, against a noise floor of 1.4 to
11 uV that follows the animal's state, the same proportions as on October
16, so no spike-band artifact was found. The evoked volley at 1 to 6 ms
is present at every delivered block (34 to 80 uV in the largest channel,
peaking on TT4) and the slow evoked potential as well. By 5 MAD crossings
the in-pulse rate on TT6, TT8 and TT12 falls to 0 to 0.3 of the 50 ms
baseline in the blocks with a low noise floor and only to 0.5 to 1.0 in
the noisy ones (blocks 1, 2, 27 to 30, 41, 44), where the crossings are
dominated by noise; the sorted units will give the cleaner per-block
measure. TT4 and TT11 show in-pulse rates above baseline in many blocks
(up to 7 and 2 times), consistent with the driven candidates of the
findings' section 8e. The quiet tetrodes (TT1 to TT3, TT13 to TT16) have
no spikes, and their crossings are noise.

The stimulation protocol, the experimenter's train-by-train log and what
the laser TTL actually recorded are in `optogenetic_stimulation.md`
(structured copy: `stimulation_log.toml`; joined with the TTL by
`scripts/stim_trains.py` into `results/`). The manifests carry no light
schedule: both sessions are daytime recordings of under an hour and the
colony schedule for this subject has not been recorded here.

Both sessions are converted (`ttm-convert`, blosc-zstd) and have
`experiment_params.json`. `badChannels`/`badTetrodes` in the manifests come
from the raw-trace check in `optogenetic_sessions_findings.md`, which also
holds the first analysis of the sessions (artifact check, MountainSort5
sort, tagging candidates, population suppression).

`scripts/` holds the analysis scripts for these sessions; they take paths
from the manifests and write bulk outputs (figures, sortings) to the data
volume under `<data_root>/<session>/` and `<data_root>/TTM-003/<experiment>/`,
and small summaries to `results/`. Run them from this workspace's
environment, in this order:

| Script | Writes |
|---|---|
| `stim_trains.py` | `results/stimulation_trains.csv`, `results/stimulation_pulses_<session>.csv`; `results/stimulation_blocks_<session>.csv` for a session without a hand log |
| `laser_pulses.py` | `results/laser_pulses_<session>.csv`: delivered, non-glitch pulses for `ttm-sort --pulses` |
| `opto_blocks.py --subject TTM-003 --experiment <E> [--blocks 24,25]` | per-block artifact and MUA suppression from windows around each train: `results/opto_blocks_<E>.{csv,json}`, `figures/blocks/opto_block<NN>.png`, `figures/opto_blocks_summary.png` |
| `channel_qc.py ... [--n-windows 12]` | per-channel std, rail fraction, MAD, crossing rate and 400 Hz comb in 60 s windows: `results/channel_qc_<E>{,_summary}.csv`, `figures/channel_qc.png` |
| `mp_baseline.py ... [--stages ...] [--max-windows N] [--tag T] [--bad-periods CSV] [--out NAME] [--template-seed N] [--per-tetrode-matching]` | the June TTM-001 production matching-pursuit pipeline unchanged: `<session>/sortings_seed42_pcafix/mp_baseline/{binary,assembled_reseed_c12,spike_coverage.npz,assembled_prod,analyzer_prod.zarr,production_scoreboard.json,baseline_timing.json}`; `--bad-periods` sorts the same binary with a `ttm-bad-periods` table's intervals masked, `--template-seed` changes only the random spikes its templates are built from, `--per-tetrode-matching` runs circus-omp on each tetrode's channels on their own (`ttm.matching`), and `--out` names the run directory beside `mp_baseline` |
| `bad_periods_compare.py ... [--a mp_baseline --b mp_baseline_masked --sorting assembled_prod] [--max-windows N] [--tag T] [--binary-run RUN] [--coverage NPZ]` | two sortings of the 48 h binary, one with bad periods masked: spikes in flagged and clean time per tetrode, clean-time purity, presence and pairing per unit: `results/bad_periods_{spikes,units}_<E>_<tag>.csv`, `results/bad_periods_compare_<E>_<tag>.json`, `figures/bad_periods/{counts,templates}_<tag>_<TT>.png` |
| `mp_candidate.py ... [--stages capture,merge,analyzer] [--tag T] [--xseed] [--extra-fixed] [--extra-no-dedup]` | the candidate: the baseline's binary, windows and seed units with `ttm.capture` in place of the matcher, then the June merge; `--xseed` adds the October 16 templates of the tagged cells: `<session>/sortings_seed42_pcafix/mp_candidate<tag>/assembled_candidate` |
| `staged_settings.py ... [--base-tag _smoke] [--windows full\|b<N>] [--floors 3.5 4.5] [--gates 0.5 ... 0.95] [--figures]`; `--summarize E1 E2 ...` | stage 3 of the staged pipeline on chosen windows at each floor and gate, the light test for every unit and train, and the sorting-free control on a short session: `results/staged_settings_<E>{,_control,_timing}.csv`, `results/staged_settings_summary.csv`, `results/staged_settings_rule.csv`, `figures/staged_settings/<E>_<window>_<role>_f<floor>.png`, `summary_<E>.png`, `rule.png` |
| `mp_staged.py ... [--stages offer,admit,merge,mua,analyzer,score] [--max-windows N] [--tag T] [--offer-from TAG] [--pulses-only] [--between-floor F --between-gate G] [--inpulse-floor F --inpulse-gate G]` | the staged pipeline: the June stages' `assembled_prod_sua`, then `ttm.staged_capture` for units that answer the light at the most recent delivered train (floor 3.5, noise-corrected gate 0.8, light test ratio 2 and p 0.001), the June merge, multi-unit bucket, analyzer and scoreboard: `<session>/sortings_seed42_pcafix/mp_staged<tag>/{offer/,admission.csv,assembled_stage3,assembled_staged,analyzer_staged.zarr,production_scoreboard.json,staged_timing.json}` |
| `tagged_cells_blocks.py --sorting <dir> --name <N>` | every unit of a sorting at every delivered block (base, onset, in-pulse and post rates, reliability, suppression profile, presence) and its match to the OPTO2 templates: `results/tagged_blocks_<E>_<N>.{csv,json}`, `results/tagged_match_<E>_<N>.csv`, `figures/tagged_blocks_<N>.png` |
| `tagged_cells_xsession.py [--tetrodes TT6 TT10 TT4 TT11]` | the control that needs no 48 h sorting: the traces around each block captured with the October 16 templates themselves: `results/tagged_xsession_<E>.{csv,json}`, `figures/tagged_xsession.png` |
| `sorting_purity.py --sorting <dir> --name <N> [--other <dir> --other-name <M>]` | per-spike purity scores, verdicts and pages for every unit of a long sorting, and the unit pairs on which two sortings disagree: `results/purity_<E>_<N>.csv`, `results/purity_match_<E>_<N>_vs_<M>.csv`, `figures/compare/purity_<N>.pdf` |
| `staged_compare.py [--tag T] [--no-pages]` | the staged sorting against the baseline and the candidate: `results/staged_admission_<E>.csv`, `results/purity_<E>_staged.csv`, `results/staged_units_<E>.csv` (stage-3 spikes, admissions, purity and refractory conflict ratio per June unit), `results/staged_presence_<E>.csv`, `results/staged_compare_<E>.json`, `figures/staged_admission.png`, `figures/compare/purity_staged{,_baseline}.pdf` |
| `staged_split.py [--tag T] [--floors ...] [--gates ...] [--target 0.1] [--gate-kind rc\|raw] [--check]` | stage-3 additions inside and between the pulses from a staged run's saved offers, and stricter floors and noise-corrected gates between the pulses re-applied to the acceptance only, with the control arm that applies them inside the pulses too: `results/staged_split_<E>{,_blocks,_check}.csv`, `results/staged_split_<E>_summary.json`, `figures/staged_split.png` |
| `opto_explore.py --subject TTM-003 --experiment <E>` | `results/opto_explore_<E>.json`, `figures/opto_*.png`, `<session>/mua_crossings_5mad.npz` |
| `opto_onset_zoom.py ...` | `results/opto_onset_zoom_<E>.json`, `figures/opto_onset_*.png` |
| `opto_sort.py ... --variant asis [--blank-ms PRE POST]` | `<session>/sortings_opto/<variant>/{preprocessed,by_group,sorting,analyzer}`, `results/units_<E>_<variant>.csv` |
| `opto_tag.py ... --variant asis` | `results/optotag_<E>_<variant>.csv`, `..._candidates.json`, `figures/optotag_*.png` |
| `opto_population.py ...` | `results/opto_population_<E>_<variant>.json`, `figures/opto_population_<variant>.png` |
| `opto_pulse_gallery.py ... [--pulses first,middle,last\|all] [--resort THR] [--thresh-mad 4.5]` | `figures/galleries/{channels,tetrodes,units,<TT>_traces}_<variant>[_resort<THR>][_<thresh>mad].pdf`, `<session>/sortings_opto/<variant>/crossings_*.npz` |
| `opto_tt6_inpulse.py ... --unit U [--tetrode TT6]` | `results/tt_inpulse_<E>_<TT>.json`, `figures/opto_<TT>_inpulse_<variant>.png` |
| `opto_tt_resort.py ... --unit U --thresholds 4.0 3.5 [--ms5 KEY=VALUE ...] [--tag T]` | `<session>/sortings_opto/<variant>/resort_<TT>_thr<thr>[_T]/`, `results/resort_<E>_<TT>[_T].csv`, `figures/opto_<TT>_resort_thr*.png` |
| `opto_tt_amplitude_split.py ... --threshold 3.5 --cluster C` | `results/ampsplit_<E>_<TT>_thr<thr>_c<C>.json`, `figures/opto_<TT>_ampsplit_*.png` |
| `opto_capture.py ... [--tetrodes TT6 TT10\|all] [--seed TT10=resort_TT10_thr4] [--templates-from DIR] [--wobble] [--noise-check] [--analyzer]` | `<session>/sortings_opto/<out>/{sorting,templates_<TT>.npz,capture_<TT>.npz,wobble_<TT>.npz,analyzer}`, `results/capture_<E>_<out>.json`, `figures/capture/<out>_<TT>_purity.pdf`, `..._noise_vs_rate.png` |
| `opto_capture_compare.py --experiments E1 E2 --out capture` | `results/capture_xsession_<E1>_<E2>_<out>.csv` |
| `tt6_floor.py ... --windows full\|b<N>\|h<X> [--floors 3.5 4.5] [--unit 22]` | the TT6 cell captured at two detection floors per window, the spikes between the floors against those above both: `results/tt6_floor_<E>.csv`, `figures/tt6_floor/<E>_<window>.png`, `..._purity.pdf`, `figures/tt6_floor/summary.png` |
| `opto_traces.py --tetrode TT6 --blocks 1,4,25 [--reference other-tetrodes] [--wire 3]` | one tetrode's four wires around chosen pulses of chosen blocks, bandpassed only or minus the median of the other tetrodes, every pulse of the block as an image, no sorting: `figures/opto_traces/<E>_<TT>_b<N>[_ref].png`, `results/opto_traces_<E>_<TT>[_ref].csv` |

`results/unit_metrics_<E>_asis.csv` (template and quality metrics per
unit) was written from the analyzers by hand on 2026-10-21.

`opto_capture.py` is the driver for `ttm.capture` (shape-based capture of
low-amplitude spikes from the main sort's templates;
`docs/developer_notes/shape_capture.md`). Its output variant (default
`capture`) has the same layout as `asis`, so `opto_tag.py` and
`opto_population.py` run on it with `--variant capture` once `--analyzer`
has built the analyzer.

## Curation notes

For the 48 h sorting made on 2026-11-03 with the pipeline of
`docs/sorting_pipeline.md` before bad channels were removed by default
(`sortings_seed42_pcafix/carry_A48_pt/assembled_reseed_c12`, CH22 kept).
Unit ids are that sorting's.

- TT1, TT2, TT3, TT13 and TT16 showed no spikes during the live
  recording, and TT14 and TT15 none and obvious signal problems (manifest
  observations). TT1 and TT2 still carry units of 1 to 2 M spikes each;
  what they are is not established.
- TT15 unit 42 is suspected to follow an intermittent 4.7 kHz line on
  CH20 and CH22 (conjecture: its mean waveform has 0.57 to 0.88 of its
  energy between 4 and 5.5 kHz, `investigations/carry-bakeoff/README.md`,
  "The aligned reference over the 48 h").
- The TT6 light-driven cell may be split between units 16 and 17: both
  respond at pulse onset.
- The templates of TT2 units 2 and 3 and TT15 units 42 and 44 end the
  recording at cosine 0.44 or less with their window-0 templates, and TT4
  unit 5 at 0.58; whether each still follows one cell should be checked.

## The second 48 h recording

`/Volumes/tetrode/TTM3/2026-11-03_09-01-38/Record Node 102/experiment1/recording1/`,
one experiment and one recording, 671 GB, on the archive since
2026-11-05. `continuous.dat` is 663,203,475,456 bytes, 5,181,277,152
samples, which is 47.97 h at 64 channels, 30 kHz, int16; the sample
numbers run from 0 without a gap. Software Time 1793718098396 ms is
2026-11-03 15:01:38 UTC, 09:01:38 America/Chicago. Daylight saving time
ended on 2026-11-01, so this session's local clock is UTC-6 where
TTM-003-48H's was UTC-5. Streams and events are those of TTM-003-48H.

The rig's naming scheme was changed before this session
(`Channel_Naming_Scheme="2"` in `settings.xml`, against 0 before), so its
`structure.oebin` names the headstage channels `A1_CH1` to `A1_CH64` and
needs no repair. The numbers are the same channels as `CH1` to `CH64` in
TTM-003-48H's repaired oebin, but the names differ, so bad channels and
channel tables of this recording use the `A1_` names.

The protocol (`stimulation_log.toml`) was pattern C (50 ms on, 1 pulse/s,
20 pulses per train), one train every 20 min, at about 0.3 mW. The TTL
(`results/stimulation_blocks_2026-11-03_09-01-38.csv`) holds 145 trains of
20 pulses, all pattern C, without the sub-millisecond toggles described
in `optogenetic_stimulation.md`. They start at
09:01:57 on 2026-11-03 and every 1200 s after that, except one interval of
1061 s between trains 87 and 88 (13:41:58 to 13:59:39 on 2026-11-04); the
last starts at 08:59:40 on 2026-11-05, 27 s before the recording ends.
`results/laser_pulses_2026-11-03_09-01-38.csv` (`laser_pulses.py`) holds
all 2,900 pulses.

The light schedule, the sleep deprivation window and the bad channel are
those of TTM-003-48H, two weeks later (experimenter, 2026-11-05): lights on
at 08:53 and off at 20:53, sleep deprivation with novel objects from 09:00
to 14:00 on 2026-11-04, and A1_CH22 (TT15), not yet re-checked with
`channel_qc.py` on this recording. The light times are local wall-clock
times in both recordings, CDT in the first and CST in the second: the
light timer follows daylight saving time (experimenter, 2026-11-05). The
experimenter thinks TT6, TT7 and TT9 moved between the two recordings and
has not yet checked the others.

`ttm-convert` wrote the blosc-zstd store on 2026-11-05 in 55 min (387.4 GB,
ratio 1.712), repairing three timestamp glitches (at samples 757,632,230,
2,368,244,966 and 3,978,857,702; `slice_table.csv`). Three 1 s stretches of
the store (start, middle, end) equal the acquisition's samples.

Since 2026-12-08 `sortings_carry/main` is the run with the defaults of
2026-12-07 (seed and re-seed at 4.5, check before picking, retirement),
sorted with `results/laser_pulses_2026-11-03_09-01-38.csv` and
`--no-pulse-relax` on the binary of the run before it, which became
`main_t55s50`: 134.26 M spikes in 99 units on all 16 tetrodes
(`investigations/pipeline-reevaluation/README.md`). `viz_bundle/`, built
on 2026-11-11 from the run now `main_t55s50` (137.17 M spikes of 55
units), had its `spikes.parquet` rebuilt on 2026-12-08 from `main`
without the 21 units `ttm-sort periodic` flags: 94.36 M spikes of 78
units.

On 2026-12-10 `sortings_carry/main` was renamed `main_nosub`, and `main`
became the run sorted with the periodic signals subtracted in the binary
stage (`ttm-sort` at 615b25c), with the same pulse table and
`--no-pulse-relax`: 117.88 M spikes in 99 units on all 16 tetrodes, and
115 units with the 16 multi-unit units (5.21 M events). The paths
recorded in both runs were rewritten to their new names, and those of
`main_t55s50`, `main_noguard` and `main_stockguard`, which were sorted
on the binary that is now `main_nosub`'s, to that binary.
`spikes.parquet` was rebuilt from the new `main` without the 19 units
`ttm-sort periodic` flags: 94.96 M spikes of 80 units. `seedrep` was
deleted.

On 2026-12-18 `sortings_carry/main` was renamed `main_pre_2026-12-16`,
and the new `main` is a sort of its binary (its `binary/` is a hard link
to that file) with `ttm-sort` at f92c627, as on TTM-003-48H ("The 48 h
recording"), with the same pulse table and `--no-pulse-relax`: 59 seed
units and 40 from re-seeds, 117.56 M spikes in 99 units on all 16
tetrodes, and 115 units with the 16 multi-unit units (5.27 M events).
Its comparison with `main_pre_2026-12-16` is in
`investigations/seed-template-sampling/README.md`. The paths recorded in
both runs were rewritten to their new names. The same day
`spikes.parquet` was rebuilt from the new `main` without the 20 units of
`main/sorting` that `ttm-sort periodic` flags (it flags 21; the other is
TT15's multi-unit unit, which `spikes.parquet` does not hold): 94.56 M
spikes of 79 units.

`sortings_carry/noisescale_seed12h` (2026-12-25) is a second carry of
the same binary, seed bank and re-seed sorts, with the snr floor held at
a slow noise level (`ttm-sort --slow-noise`): 119.05 M spikes in 99
units. It is compared with `main` in
`investigations/slow-noise-bar/README.md` and replaces nothing.
On TT5 two similar units, `main`'s 16 and 2014, change places between
the two sorts between hours 24 and 36, and which sort follows the cells
through is not known.

## The sleep deprivation recording

`TTM-003-SD1` (`2026-11-07_09-29-59`, 5.03 h) holds only recording2 of
experiment1. Its `settings.xml` was uploaded on 2026-11-10, with the
same Channel Map as the second 48 h recording. Laser pulses (TTL line 1,
20 ms, 0.14 mW) and shams (line 3, 10 ms) ran in its first and last hour
(the manifest, `optogenetic_stimulation.md`, `scripts/sd_events.py`);
`results/laser_pulses_2026-11-07_09-29-59.csv` holds the 960 laser
pulses, in seconds from the first sample. The sleep deprivation, with
novel objects, ran from 09:00 to 14:30 (experimenter, 2026-11-10 and
2026-11-11), against 09:00 to 14:00 in the
protocol (`docs/plans/2026-11-06_sd_first_last_hour_stimulation.md`),
and from 09:00 to 09:30, before the recording started, the experimenter
tested pulse levels. The recording runs from 09:30:20 to 14:32:08, so
the first pulse window (09:30:32 to 10:30:16) lies 0.5 to 1.5 h into
the deprivation, after the test pulses, and the second (13:31:18 to
14:31:02) covers its last hour, where the protocol put the windows in
its first and last hour. The SWA and EMG figures draw the deprivation.

Steps 1 to 5 of `docs/pipeline.md`, with `ttm-bad-periods` after step 2,
ran on 2026-11-10. `ttm-convert` wrote the blosc-zstd store in 3.7 min of
wall time (42.4 GB, ratio 1.641, no timestamp glitches). Three 1 s
stretches of the store (start, middle, end) equal the acquisition's
samples, and its time vector is the sample index over 30 kHz to within
0.5 us, the same time base as the pulse table. `ttm-bad-periods` flags
one to four 3 s intervals per tetrode, 12 s at most (TT13).
`ttm-make-lfp --subsample 125`, `ttm-swa all` and `ttm-emg --full` (TT5,
TT8 and TT12) followed; the 30 min EMG check was skipped, as its window
starts 10 h in.

`ttm-sort all --pulses results/laser_pulses_2026-11-07_09-29-59.csv
--no-pulse-relax`, with the circus-omp fix and the amplitude guard (the
stages and terms are in `docs/sorting_pipeline.md`), took 2.98 h of wall
time at 33.7 GB peak memory: the preprocessed binary 8.4 min with its
wire timing, the MountainSort5 seed sort of window 0 17 min, the carry
2.2 h over eleven 30 min windows (the last 1.8 min long) and the
analyzer stage 21 min (noise levels, multi-unit events, PC metrics and
the SortingAnalyzer, which took 8.1 min of it). The seed sort found 51
units, 46 with an SNR of 5 or more and at least 100 spikes, and 39 after
merging at cosine 0.95. The carry re-seeds every 12 windows, so with 11
windows every unit comes from the seed sort of window 0. The amplitude
guard reset 2,488 fits with an amplitude over 10 to 1 (1,493 in window
2, 951 in window 7, 44 in window 4). The sorting has 11,122,108 spikes in
39 units on 15 tetrodes; TT3 has none. The analyzer adds one multi-unit
unit on each of those tetrodes (428,090 spikes), 54 units in all.

On 2026-12-07 this run was renamed `sortings_carry/main_t55s50`, and
`main` became the run with the defaults of that day (seed and re-seed at
4.5, check before picking, retirement), sorted with the same pulse table
and `--no-pulse-relax` on the same binary: 12,595,819 spikes in 54 units
on all 16 tetrodes, and 70 units with the 16 multi-unit units (322,968
events). The comparison of the two, and the units of each that lock to the
100 Hz clock cycle or to the 20.07 Hz bursts, are in
`investigations/pipeline-reevaluation/README.md`. On 2026-12-08 the viz
bundle's `spikes.parquet` was rebuilt from `main` without the 9 units
`ttm-sort periodic` flags: 8.56 M spikes of 45 units.

On 2026-12-10 `sortings_carry/main` was renamed `main_nosub`, and `main`
became the run sorted with the periodic signals subtracted in the binary
stage (`ttm-sort` at 68103d6), with the same pulse table and
`--no-pulse-relax`: 10,232,382 spikes in 55 units on all 16 tetrodes,
and 71 units with the 16 multi-unit units (344,207 events). The paths
recorded in both runs were rewritten to their new names, and those of
`main_t55s50`, `peel`, `seed_ms5-t45`, `seed_ms5-t45s45`,
`t45_peel_cos0` and `t45s45_peel_cos0`, which were sorted on the binary
that is now `main_nosub`'s, to that binary; `main_t55s50/binary`, a link
to `../main/binary`, now links to `../main_nosub/binary`. The binary of
`cleaned` (`binary_cleaned`) is gone, so its analyzer cannot load its
recording. `spikes.parquet` was rebuilt from the new `main` without the
6 units `ttm-sort periodic` flags: 9.37 M spikes of 49 units. `seedrep`
and `dither_control` were deleted.

On 2026-12-21 `sortings_carry/main` was renamed `main_pre_2026-12-16`
and `sortings_carry/resort` was renamed `main`. The new `main` is
`ttm-sort all --run resort` at f92c627, run on 2026-12-19 with the same
pulse table and `--no-pulse-relax`, as on TTM-003-48H ("The 48 h
recording"). The library also held 1b1f482, the opt-in `--noise-scale`,
which the run does not use. Unlike on TTM-003-48H, the run built the
binary again, since `main_pre_2026-12-16`'s was made at 68103d6, before
77d7358 kept a burst with one neighbour in its train inside bad periods
and 66adba1 took each block's mean cycle over 500 cycles and its mean
burst over 50 (`docs/sorting_pipeline.md`, step 2). The two binaries
differ in 2 of their 302 blocks of 60 s. The seed sort kept 55 units,
and the recording's 11 windows leave no re-seed. The new `main` has
10,238,628 spikes in 55 units on all 16 tetrodes, and 71 units with the
16 multi-unit units (342,310 events). Its comparison with
`main_pre_2026-12-16` is in
`investigations/seed-template-sampling/README.md`. The paths recorded in
both runs were rewritten to their new names. `main_t55s50`'s analyzer
parameters still named its sorting `main/sorting`, from before
2026-12-07, when it was `main`, and now name `main_t55s50/sorting`. The
records of their inputs before a rename that `main_t55s50` and `peel`
keep (`inputs_before_rename`) still say `main` for what is now
`main_t55s50`. Both runs keep their binaries, 64 GB each. The same day
`spikes.parquet` was rebuilt from the new `main` without the 6 units of
`main/sorting` that `ttm-sort periodic` flags (it flags 7; the other is
TT15's multi-unit unit, which `spikes.parquet` does not hold): 9.38 M
spikes of 49 units.
