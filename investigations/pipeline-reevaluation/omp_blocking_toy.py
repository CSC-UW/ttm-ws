"""Does a template that circus-omp cannot select hide another template's spikes on other channels?

Four channels of white noise (sd 1), 30 kHz. Template A has its waveform on channel 0 only, with a peak of
--peak-a; template B on channel 3 only, with a peak of --peak-b. The trace holds isolated spikes of B every 50 ms at
full size and no spikes of A. Each matcher runs with its defaults (amplitudes [0.6, inf]) in 1 s chunks; printed per
matcher: B's spikes found (within 3 samples) and the fits of A. With --no-a, the same without template A.

PYTHONPATH=packages/ttm/src:investigations/pipeline-reevaluation .venv/bin/python omp_blocking_toy.py [--seeds 0 1 2]
"""
import argparse

import numpy as np
from spikeinterface.core import NumpyRecording, Templates
from spikeinterface.sortingcomponents.matching import find_spikes_from_templates

import omp_masked
import omp_release

ap = argparse.ArgumentParser()
ap.add_argument("--peak-a", type=float, default=100.0)
ap.add_argument("--peak-b", type=float, default=8.0)
ap.add_argument("--seeds", type=int, nargs="+", default=[0, 1, 2])
ap.add_argument("--seconds", type=float, default=4.0)
ap.add_argument("--no-a", action="store_true")
args = ap.parse_args()
omp_masked.register()
omp_release.register()
MATCHERS = {"release stock": ("circus-omp-release", {}), "release unblocked": ("circus-omp-release-unblocked", {}),
            "pin stock": ("circus-omp", {}), "pin unblocked": ("circus-omp-unblocked", {})}

fs, nbefore, n = 30000.0, 30, 90
t = np.arange(n) - nbefore
wave = -np.exp(-0.5 * (t / 4.0) ** 2) + 0.3 * np.exp(-0.5 * ((t - 15) / 8.0) ** 2)
wave /= np.abs(wave).max()
T = np.zeros((2, n, 4), np.float32)
T[0, :, 0] = args.peak_a * wave
T[1, :, 3] = args.peak_b * wave
if args.no_a:
    T = T[1:]
b_index = len(T) - 1
norms = np.sqrt((T.astype(np.float64) ** 2).sum((1, 2)))
print(f"norms {np.round(norms, 1)}; B's product with its own spike {norms[-1] ** 2:.0f}, "
      f"sd of each template's product with the noise {np.round(norms, 1)}")
for seed in args.seeds:
    rng = np.random.default_rng(seed)
    num = int(args.seconds * fs)
    x = rng.normal(0, 1, (num, 4)).astype(np.float32)
    spikes = np.arange(int(0.025 * fs), num - n, int(0.05 * fs))
    for s in spikes:
        x[s - nbefore : s - nbefore + n] += T[b_index]
    rec = NumpyRecording([x], sampling_frequency=fs)
    tpl = Templates(templates_array=T, sampling_frequency=fs, nbefore=nbefore, is_in_uV=False,
                    channel_ids=rec.channel_ids, unit_ids=np.arange(len(T)), probe=None)
    line = [f"seed {seed}: {spikes.size} spikes of B"]
    for name, (method, kw) in MATCHERS.items():
        out = find_spikes_from_templates(rec, tpl, method=method, method_kwargs=kw,
                                         job_kwargs=dict(n_jobs=1, chunk_duration="1s", progress_bar=False))
        fb = np.sort(out["sample_index"][out["cluster_index"] == b_index])
        i = np.clip(np.searchsorted(fb, spikes), 1, max(len(fb) - 1, 1))
        near = np.minimum(np.abs(fb[i - 1] - spikes), np.abs(fb[np.minimum(i, len(fb) - 1)] - spikes)) if fb.size else np.full(spikes.size, 99)
        n_a = int((out["cluster_index"] != b_index).sum())
        line.append(f"{name}: B found {int((near <= 3).sum())}, A fits {n_a}")
    print(" | ".join(line), flush=True)
