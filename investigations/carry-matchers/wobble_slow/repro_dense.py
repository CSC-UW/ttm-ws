"""Wobble with amplitude scaling (threshold 0) on synthetic 4-channel data: 1 s of unit white noise ("quiet") and
1 s with a band-limited burst of RMS BURST_RMS added ("burst"), as in a large artifact. Prints the spikes found and
the seconds per chunk for the spikeinterface tree on PYTHONPATH. Needs numpy, scipy, spikeinterface (and numba for
the fixed wobble).

Run: PYTHONPATH=<spikeinterface>/src python repro_dense.py [BURST_RMS ...]   (default: 3 6 12)
"""

import sys
import time

import numpy as np
import scipy.signal

from spikeinterface.core import NumpyRecording, Templates
from spikeinterface.sortingcomponents.matching import wobble

FS = 30000
PARAMETERS = dict(threshold=0.0, approx_rank=4, jitter_factor=8, amplitude_variance=1.0, refractory_period_frames=10,
                  visibility_threshold=0.0, scale_min=0.0, scale_max=float("inf"))


def make_templates(rng, num_units=5, num_samples=90, nbefore=30):
    t = np.arange(num_samples)
    out = []
    for _ in range(num_units):
        c, w = rng.uniform(-2, 2), rng.uniform(1.5, 3.0)
        shape = -np.exp(-0.5 * ((t - nbefore - c) / w) ** 2) + 0.4 * np.exp(-0.5 * ((t - nbefore + 12 - c) / (2 * w)) ** 2)
        out.append(np.outer(shape, rng.uniform(0.3, 1.0, 4)) * rng.uniform(5, 15))
    return np.asarray(out, dtype=np.float32)


def main():
    rms_list = [float(x) for x in sys.argv[1:]] or [3.0, 6.0, 12.0]
    rng = np.random.default_rng(0)
    templates_array = make_templates(rng)
    margin = 300
    n = FS + 2 * margin
    quiet = rng.standard_normal((n, 4))
    b, a = scipy.signal.butter(3, [300, 3000], btype="band", fs=FS)
    burst = scipy.signal.lfilter(b, a, rng.standard_normal((n, 4)) @ rng.standard_normal((4, 4)), axis=0)
    burst /= burst.std()
    chunks = {"quiet": quiet.astype(np.float32)}
    for rms in rms_list:
        chunks[f"burst rms {rms:g}"] = (quiet + rms * burst).astype(np.float32)
    recording = NumpyRecording([quiet.astype(np.float32)], sampling_frequency=FS)
    templates = Templates(templates_array=templates_array, sampling_frequency=FS, nbefore=30, is_in_uV=False,
                          channel_ids=recording.channel_ids, unit_ids=np.arange(len(templates_array)), probe=None)
    matcher = wobble.WobbleMatch(recording, templates, parameters=PARAMETERS, engine="numpy", shared_memory=True)
    print(f"{wobble.__file__}\nfixed wobble: {hasattr(wobble, '_JointFit')}")
    matcher.compute_matching(chunks["quiet"][:3000].copy(), 0, 0, 0)  # untimed: numba compiles or loads its cache
    for name, traces in chunks.items():
        t0 = time.perf_counter()
        spikes = matcher.compute_matching(traces.copy(), 0, 0, 0)
        print(f"{name:14s} {len(spikes):6d} spikes {time.perf_counter() - t0:8.2f} s", flush=True)
    matcher.clean()


if __name__ == "__main__":
    main()
