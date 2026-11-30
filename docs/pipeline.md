---
title: Per-subject pipeline and command-line tools
updated: 2026-11-30
---

# Per-subject pipeline

Every tool takes the experiment it works on from a manifest and every path
from the per-machine config (`docs/SETUP.md`, section 5). Select the
experiment with `--manifest subjects/<id>/experiments/<NAME>.toml`, or
`--subject ID --experiment NAME`, or `TTM_SUBJECT`/`TTM_EXPERIMENT` in the
environment. There is no default.

| Step | Command | Reads | Writes |
|---|---|---|---|
| 1. Convert | `ttm-convert [--compressor blosc-zstd] [--compressor wavpack --bps 2.25]` | raw acquisition on the `archive` remote | `<session>/<session>.<compressor>.zarr`, `slice_table.csv`, `conversion_results.json` |
| 2. Experiment params | `ttm-experiment-params` | manifest + `slice_table.csv` (or the acquisition's first `sync_messages.txt`) | `<subject>/<experiment>/experiment_params.json` |
| 3. LFP | `ttm-make-lfp [--subsample 125] [--check-plot]` | blosc-zstd store | `<session>.lfp.zarr` (625 Hz), `<session>.lfp.125hz.zarr` (tetrode leads) |
| 4. SWA | `ttm-swa all` (or `inst`, `stft`, `plot`) | 625 Hz LFP, params | `delta.idelta.zarr`, `stft_bandpowers.zarr`, `figures/swa_*.png` |
| 5. EMG | `ttm-emg --full` (default: 30 min window, plot only) | blosc-zstd store, `slice_table.csv`, `delta.idelta.zarr` | `synthetic_emg_methods.zarr`, `figures/emg_*.png` |
| 6. IMU | `ttm-imu` | the raw acquisition's IMU stream, `slice_table.csv`; EMG and SWA stores for the plots | `<session>.imu.zarr`, `imu_movement.zarr`, `figures/imu_*.png` |
| 7. Sort | `ttm-sort all [--pulses CSV] [--run NAME]` (steps and parameters in `docs/sorting_pipeline.md`; `ttm-sort analyzer` alone builds the analyzer of an exported sorting) | store, bad periods, laser pulses | `<session>/sortings_carry/<run>/`, its analyzer `analyzer.zarr` |
| 8. Curate | `ttm-curation-manifest`, `ttm-fetch-bundle curation`, `ttm-curate` | analyzer + the recording it was sorted from | `curation_bundles/<sorting>.manifest.json` |
| 9. View | `ttm-viz-bundle [--no-imu]`, `ttm-fetch-bundle viz`, `ttm-loupe [--no-imu]` | EMG, IMU movement when `ttm-imu` has made it, 125 Hz LFP, sorting | `<session>/viz_bundle/` |

`<session>` is `<data_root>/<session>/`, `<subject>/<experiment>` is
`<data_root>/<subject>/<experiment>/`. Steps 1 to 7 run on the server; 8 and
9 are hand-offs to a laptop. The library functions behind each step are in
`packages/ttm/README.md`. `docs/data_products.md` draws every product,
what makes it and its size.

## Observations

Each experiment manifest can carry `[[observations]]` tables: notes on the
recording's quality and conditions (what the experimenter saw live, which
wires were noisy, what happened when), each with `note`, `source`, `date`
and optionally `scope` (tetrodes or channels) and `start`/`end`. They are
the first thing to read before curating or interpreting a recording, and
`ttm-experiment-params` copies them to `experiment_params.json` beside
the derived data. `subjects/ttm-003/experiments/TTM-003-48H.toml` has
examples.

## Conversion (step 1)

`get_recording` concatenates every Open Ephys experiment of the session on the
real per-sample sync clock, reorders channels to tetrode order, attaches the
tetrode `ProbeGroup`, and annotates provenance; `convert_recording` writes a
Zarr store chunked one tetrode per chunk. The chunking and compressor choice
is the result of `investigations/zarr-compression/`
(blosc-zstd lossless at 1.73x, WavPack bps 2.25 lossy at 7.1x). Both
stores of TTM-001's 48 h were sorted with MountainSort5: on well-isolated
units the WavPack store's sort agreed with the lossless store's at 0.71
to 0.77, against 0.82 to 0.88 for near-lossless and integer inputs
(`investigations/spike-sorting/SORTING_COMPARISON_FINDINGS.md`), and the
sorting pipeline reads the lossless store (`docs/sorting_pipeline.md`,
step 0). Pass `--compressor` twice to write both stores.

The 48 h TTM-001 conversion took about 2 h per store with 32 jobs. Check
`df -h` on the data volume first: the blosc store is ~352 GB.

## LFP (step 3)

Two anti-aliased decimation stages (30000 -> 3750 -> 625 Hz), float32
microvolts, the session time vector carried through. `--subsample 125` keeps
one lead channel per tetrode and decimates by 5; the viewer draws that store.
`--check-plot` writes trace and PSD overlays to `<experiment>/figures/`.

## SWA and EMG (steps 4 and 5)

`ttm-swa inst` is bandpass 0.5-4 Hz + Hilbert envelope, decimated to 125 Hz,
averaged per tetrode (the `wisc_ecephys_tools` rat recipe without bipolar
referencing). `ttm-swa stft` is the `findlay2025a` 4 s DPSS STFT recipe,
q=2, bands delta/vlad/theta/sigma/gamma, averaged per tetrode. `ttm-swa plot`
draws both delta estimates with the light/dark cycle and deprivation window
from `experiment_params.json`; outliers are replaced at plot time only.

`ttm-emg` computes `ecephys.xrsig.synthetic_emg` on one channel each of
the manifest's `emgTetrodes` (the first channel of each that is not in
`badChannels`; none may be in `badTetrodes`), decimated to 1500 Hz, both
estimators, each Open Ephys experiment separately so the inter-experiment
gap survives on the session timeline. The store's `tetrodes` and
`channels` attributes name what it used. There is no default: TTM-001's
manifests name TT1, TT8 and TT16, and an experiment without
`emgTetrodes` needs `--tetrodes`. Run it without `--full` first (a 30 min window 10 h in) to check
the channels, then `--full` to write the store.

## IMU (step 6)

`ttm-imu` reads the headstage IMU straight from the raw acquisition rather
than through SpikeInterface, which times this stream by its own sample
numbers divided by 100: 15 ms before its timestamps in TTM-003-48H, and not
on the session timeline. The headstage's BNO055 records only its fused
outputs, at 100 Hz: Euler angles, a quaternion, linear acceleration with
gravity removed, the gravity vector, temperature and four calibration-status
channels. There is no raw gyroscope, accelerometer or magnetometer channel.
`<session>.imu.zarr` keeps every channel in physical units, stored as the
recorded int16 counts with their scale (249 MB for TTM-003-48H), and flags
quaternions that repeat the previous sample (`stale`, 4.8% of TTM-003-48H's
samples). Sample times are the stream's counter fitted against its
`timestamps.npy` and placed on the session timeline through the slice table,
as the neural stream is.

`imu_movement.zarr` holds two measures of head movement in 50 ms bins:
angular speed (rad/s), the rotation between consecutive quaternions summed
over the bin and divided by its duration, and the RMS of linear acceleration
about its 1 s running mean (m/s^2). The running mean removes a constant
offset of about 0.1 m/s^2 seen in sleep. In TTM-003-48H both follow the
synthetic EMG's `per_window` estimator over the whole 48 h (Spearman 0.76
for angular speed and 0.78 for linear acceleration in 1 s bins, 0.90 and
0.91 in 60 s bins). The plots put them between EMG and SWA for the whole
session and for the 10 min windows that `ttm-emg --full` zooms to: around
the lowest and the highest EMG outside the deprivation, and the middle of
the deprivation. `docs/developer_notes/imu.md` has the stream's timing, its
stale samples and the open question about its calibration channels.

## Curation (step 8)

On the server, `ttm-curate` opens the selected experiment's chunk-tracked
analyzer (`sortings_seed42_pcafix/tracked_48h/analyzer_clustered.zarr` by
default, or `--analyzer PATH`) in spikeinterface-gui. `--mode web` (default)
serves on `localhost:8000` without opening a browser; tunnel with
`ssh -N -L 8000:localhost:8000 <you>@tononi-2`. `--mode desktop` needs a
display. `--style grahams_curation` applies the layout, per-view settings and
unit-list columns shipped in `ttm/assets/`.

For a laptop, curation data are too large to stage: the analyzer is ~2.5 GB
and the recording it was sorted from ~352 GB. `ttm-curation-manifest` writes
a JSON listing those two items with the relative path each must land at, so
the analyzer's relative link to its recording keeps resolving after the copy.
Then on the laptop:

```bash
ttm-fetch-bundle curation --subject TTM-001 --experiment TTM-001-48H --dest /Volumes/Drive/2026-05-27_09-07-52
ttm-curate --bundle /Volumes/Drive/2026-05-27_09-07-52 --mode desktop --style grahams_curation
```

`--no-traces` at manifest, fetch or launch time skips the recording and
curates without the raw-traces view. Only the blosc-zstd store is ever
offered for traces: it is the exact data the sort was produced from.

The exception is a `ttm-sort` run's analyzer,
`<session>/sortings_carry/<run>/analyzer.zarr`; open it on the server with
`ttm-curate --analyzer` and that path. It was built on the run's binary
(`<session>/sortings_carry/<run>/binary/`, about 660 GB for TTM-003-48H),
not on the store, and its traces link to that binary. Since
`ttm-curation-manifest` offers only the store, a laptop bundle of a
`ttm-sort` analyzer is made with `--sortings-subdir sortings_carry
--sorting <run> --analyzer-name analyzer.zarr --no-traces`.

The analyzer's persisted unit properties (`tier`, `tier_level`, `n_chunks`,
`track_hours` from `investigations/spike-sorting/45_add_curation_unit_properties.py`;
`unitrefine_neural_prob`, `unitrefine_label` from
`ttm.unitrefine_advisory`) are sortable columns in the unit
list. The UnitRefine columns are an advisory ranking: sort by
`unitrefine_neural_prob`, do not threshold at the 0.5 label.

## Visualization (step 9)

`ttm-viz-bundle` assembles `<session>/viz_bundle/`: the EMG store and,
when `ttm-imu` has made it and `--no-imu` is not given, the IMU movement
store copied verbatim, the 125 Hz LFP re-exported as a plain xarray zarr (a
SpikeInterface-saved zarr is not directly `xr.open_zarr`-able), the sorting
flattened to `spikes.parquet` in session seconds (one `sample_index_to_time`
pass over the whole spike vector), the loupe `state_definitions.json`, and a
`manifest.json` with per-tetrode separator boundaries. The default sorting
is `blosc-43200s-train3600s`; override with `--sorting`.

```bash
ttm-fetch-bundle viz --subject TTM-001 --experiment TTM-001-48H --dest /Volumes/Drive/ttm_nod_viz
ttm-loupe --data-dir /Volumes/Drive/ttm_nod_viz
```

`ttm-loupe` needs only the `viz` extra: no SpikeInterface, no source
recording, no server mounts. Panes: both EMG estimators, the two IMU movement measures when the bundle
has them (`--no-imu` hides them), the 16 LFP leads
coloured by tetrode with the Open Ephys "Classic" palette, and a single-pane
raster with horizontal separators between tetrodes. Interval scoring uses
the bundled state definitions.

## Fetching

`ttm-fetch-bundle` uses rclone and the `server` remote of the per-machine
config, an rclone `remote:path` pointing at the server's data root (for
example `tononi-2:/nvme/neuropixels/tetrode_data`). `--no-check-dest` is the
default for a first one-way copy; `--check` checksums for resumable re-runs.

## Checking a re-run

`scripts/snapshot_derived.py snapshot` summarises an experiment's derived
products into a JSON file and `compare` diffs two summaries. Baselines for
TTM-001 and what they showed are in `docs/baselines/README.md`.
