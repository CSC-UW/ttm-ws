"""Write a sorting binary with the clock cycle and the bursts subtracted (clean.py), block by block.

Usage: python clean_binary.py SRC_BINARY OUT_BINARY (--detect BINARY | --detect-store ZARR --drop CH ...)
       [--block-s 60] [--align envelope|inband|median] [--start-s S --end-s E] [--workers 8] [--overwrite]

Each block of BLOCK_S seconds (60 by default; 300 s blocks with 16 workers each spent almost all
their time in page faults on tononi-2) is read with 0.1 s on each side, cleaned with its own mean cycle and
mean burst, and its interior written. With --start-s/--end-s only that span is written, from frame
0 of the output. OUT_BINARY gets SRC_BINARY's metadata files and a `cleaning.json`.
"""

import argparse
import json
import pathlib
import shutil
import subprocess
import time
from concurrent.futures import ProcessPoolExecutor

import numpy as np

import clean as cl

MARGIN = 3000
_G = {}


def _init(src_raw, n_frames, n_ch, out_raw, out_frames, det, drop, group, align, block, offset):
    import spikeinterface as si

    _G.update(src=np.memmap(src_raw, np.int16, "r", shape=(n_frames, n_ch)),
              out=np.memmap(out_raw, np.int16, "r+", shape=(out_frames, n_ch)), group=group, align=align,
              block=block, offset=offset, n_frames=n_frames)
    if det.endswith(".zarr"):
        r = si.read_zarr(det)
        _G["det"] = r.remove_channels([c for c in r.channel_ids if str(c) in set(drop)])
    else:
        _G["det"] = si.load(det)


def _block(b0):
    g = _G
    a = max(0, b0 - MARGIN)
    e = min(g["n_frames"], b0 + g["block"] + MARGIN)
    x = np.asarray(g["src"][a:e], np.float32)
    det = g["det"].get_traces(start_frame=a, end_frame=e).astype(np.float32)
    y, peaks = cl.clean_block(x, det, a, group=g["group"], align=g["align"])
    i0, i1 = b0 - a, min(b0 + g["block"], e) - a
    g["out"][b0 - g["offset"]:b0 - g["offset"] + (i1 - i0)] = np.clip(np.round(y[i0:i1]), -32768, 32767).astype(np.int16)
    return b0, int(((peaks >= i0) & (peaks < i1)).sum())


def main(a):
    import spikeinterface as si

    src = pathlib.Path(a.src)
    out = pathlib.Path(a.out)
    rec = si.load(src)
    kw = json.loads((src / "binary.json").read_text())["kwargs"]
    assert kw["dtype"] == "<i2" and kw.get("file_offset", 0) == 0 and kw.get("time_axis", 0) == 0
    n_frames, n_ch = rec.get_num_frames(), rec.get_num_channels()
    fs = rec.get_sampling_frequency()
    start = int(a.start_s * fs) // cl.CYCLE * cl.CYCLE if a.start_s is not None else 0
    end = min(n_frames, int(a.end_s * fs)) if a.end_s is not None else n_frames
    block = int(a.block_s * fs) // cl.CYCLE * cl.CYCLE
    if out.exists() and not a.overwrite:
        raise FileExistsError(f"{out} exists; --overwrite writes over it")
    out.mkdir(parents=True, exist_ok=True)
    for f in src.iterdir():
        if f.name != "traces_cached_seg0.raw":
            if f.is_dir():
                shutil.copytree(f, out / f.name, dirs_exist_ok=True)
            else:
                shutil.copy2(f, out / f.name)
    out_raw = out / "traces_cached_seg0.raw"
    np.memmap(out_raw, np.int16, "w+", shape=(end - start, n_ch)).flush()
    det = a.detect_store or a.detect
    group = np.asarray(rec.get_property("group")).astype(int)
    t0 = time.time()
    counts = {}
    with ProcessPoolExecutor(a.workers, initializer=_init,
                             initargs=(str(src / "traces_cached_seg0.raw"), n_frames, n_ch, str(out_raw), end - start,
                                       det, a.drop, group, a.align, block, start)) as ex:
        for b0, nb in ex.map(_block, range(start, end, block)):
            counts[b0] = nb
    commit = subprocess.run(["git", "rev-parse", "HEAD"], capture_output=True, text=True,
                            cwd=pathlib.Path(__file__).parent).stdout.strip()
    (out / "cleaning.json").write_text(json.dumps({
        "source": str(src), "detection": det, "dropped_from_detection": a.drop, "align": a.align,
        "block_s": a.block_s, "start_frame": start, "end_frame": end, "script": str(pathlib.Path(__file__).resolve()),
        "commit": commit, "seconds": round(time.time() - t0), "bursts_per_block": {str(k): v for k, v in sorted(counts.items())},
    }, indent=1) + "\n")
    print(f"{(end - start) / fs / 3600:.2f} h in {time.time() - t0:.0f} s, {sum(counts.values())} bursts -> {out}")


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("src"); ap.add_argument("out")
    ap.add_argument("--detect", default=None); ap.add_argument("--detect-store", default=None)
    ap.add_argument("--drop", nargs="*", default=[])
    ap.add_argument("--block-s", type=float, default=60.0); ap.add_argument("--align", default="envelope")
    ap.add_argument("--start-s", type=float, default=None); ap.add_argument("--end-s", type=float, default=None)
    ap.add_argument("--workers", type=int, default=8)
    ap.add_argument("--overwrite", action="store_true")
    main(ap.parse_args())
