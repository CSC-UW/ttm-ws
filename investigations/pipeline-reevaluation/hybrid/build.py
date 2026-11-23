"""Write the hybrid's sorting binary: TTM-003-SD1's raw store (without the main sort's dropped channels) for
its first SECONDS (all of it when omitted), the donors' segments added (inject.py), then exactly ttm-sort's
binary stage: preprocess_for_sorting with FREQ_MAX ("none": high-pass only) and SD1's wire timing (the main
sort's, sliced to the crop), rounded to int16. The wire timing is not re-estimated on the hybrid, so the
donors' inverse shifts (cut.py) and the alignment are the same numbers.
~/projects/ttm-ws/.venv/bin/python build.py NAME FREQ_MAX [SECONDS]   ->  OUT/<NAME>/binary"""
import glob
import json
import os
import sys
import time

sys.dont_write_bytecode = True

import numpy as np

import hyb
from inject import InjectedRecording


def hybrid_recording(seconds=None, files=None):
    """The raw SD1 crop with the donors added, before any filtering."""
    import spikeinterface as si

    st = si.read_zarr(hyb.store_path(hyb.TARGET))
    st.reset_times()
    raw = st.remove_channels(hyb.dropped(hyb.TARGET))
    n = raw.get_num_frames() if seconds is None else int(seconds * hyb.FS)
    raw = raw.frame_slice(0, n)
    files = sorted(glob.glob(f"{hyb.OUT}/donors/d*.npz")) if files is None else files
    for f in files:
        assert int(np.load(f)["n_target"]) >= n, f"{f} was cut for a shorter target"
    return InjectedRecording(raw, files), raw, files


def timing_for(n):
    from ttm.reference import slice_wire_timing

    tm = dict(np.load(f"{hyb.main_run(hyb.TARGET)}/wire_timing.npz"))
    return slice_wire_timing(tm, 0, n)


def main():
    from ttm.sorting import preprocess_for_sorting, quantize_int16

    name, fm = sys.argv[1], sys.argv[2]
    freq_max = None if fm.lower() == "none" else float(fm)
    seconds = float(sys.argv[3]) if len(sys.argv) > 3 else None
    inj, raw, files = hybrid_recording(seconds)
    n = raw.get_num_frames()
    out = f"{hyb.OUT}/{name}"
    os.makedirs(out, exist_ok=True)
    pp = quantize_int16(preprocess_for_sorting(inj, wire_timing=timing_for(n), freq_max=freq_max))
    t0 = time.time()
    pp.save(format="binary", folder=f"{out}/binary", dtype="int16", n_jobs=64, chunk_duration="1s",
            progress_bar=False, overwrite=True)
    json.dump(dict(target=hyb.TARGET, seconds=n / hyb.FS, freq_max=fm, donors=[os.path.basename(f) for f in files],
                   wire_timing=f"{hyb.main_run(hyb.TARGET)}/wire_timing.npz (sliced)"),
              open(f"{out}/hybrid.json", "w"), indent=1)
    print(f"{name}: {n / hyb.FS:.0f} s, freq_max {fm}, {len(files)} donors, binary in {(time.time() - t0) / 60:.1f} min",
          flush=True)


if __name__ == "__main__":
    main()
