"""A copy of an int16 sorting binary with 1 count added to or taken from a random share of its samples,
half each way, so a sort of it is a replicate of the source's sort that differs from it by about as
much as rounding before or after a subtraction does (ttm.periodic_subtraction's output differs from
`main/binary` by 1 count in 0.24 to 0.26 of the samples where it subtracts nothing).
With --frames, only the first FRAMES frames, as for a binary_cleaned of part of a session.
~/projects/ttm-ws/.venv/bin/python dither_binary.py SRC_BINARY OUT [--share 0.25] [--seed 0] [--frames N]"""
import argparse
import json
import pathlib
import shutil

import numpy as np


def main(a):
    src, out = pathlib.Path(a.src), pathlib.Path(a.out)
    kw = json.loads((src / "binary.json").read_text())["kwargs"]
    assert kw["dtype"] == "<i2" and kw.get("file_offset", 0) == 0 and kw.get("time_axis", 0) == 0
    out.mkdir(parents=True, exist_ok=False)
    for f in src.iterdir():
        if f.suffix != ".raw":
            (shutil.copytree if f.is_dir() else shutil.copy2)(f, out / f.name)
    n_ch = kw["num_channels"]
    raws = sorted(src.glob("traces_cached_seg*.raw"))
    assert len(raws) == 1
    x = np.memmap(raws[0], np.int16, "r").reshape(-1, n_ch)
    if a.frames is not None:
        x = x[:a.frames]
    y = np.memmap(out / raws[0].name, np.int16, "w+", shape=x.shape)
    rng = np.random.default_rng(a.seed)
    step = 3_000_000
    for i in range(0, len(x), step):
        blk = x[i:i + step].astype(np.int32)
        u = rng.random(blk.shape)
        blk += (u < a.share / 2).astype(np.int32) - ((u >= a.share / 2) & (u < a.share)).astype(np.int32)
        y[i:i + step] = np.clip(blk, -32768, 32767).astype(np.int16)
    y.flush()
    (out / "dither.json").write_text(json.dumps({"source": str(src), "share": a.share, "seed": a.seed,
                                                 "frames": int(x.shape[0])}) + "\n")
    print(f"{out}: {x.shape[0]} frames, {n_ch} channels, share {a.share}")


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("src"); ap.add_argument("out")
    ap.add_argument("--share", type=float, default=0.25)
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--frames", type=int, default=None)
    main(ap.parse_args())
