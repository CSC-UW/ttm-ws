"""Two binaries of one session (ttm-sort's binary stage) compared in blocks: each block (start frame) where any
sample differs, with how many samples differ, on how many channels, and the largest difference in counts.
args: binary_dir_a binary_dir_b [block_s, default 60]"""
import sys, json, pathlib, numpy as np
a, b = (pathlib.Path(p) for p in sys.argv[1:3])
block_s = float(sys.argv[3]) if len(sys.argv) > 3 else 60.0
ka, kb = (json.loads((d / "binary.json").read_text())["kwargs"] for d in (a, b))
assert ka["num_channels"] == kb["num_channels"] and ka["dtype"] == kb["dtype"] and ka["channel_ids"] == kb["channel_ids"]
nch, fs = ka["num_channels"], ka["sampling_frequency"]
A, B = (np.memmap(d / "traces_cached_seg0.raw", dtype=ka["dtype"], mode="r").reshape(-1, nch) for d in (a, b))
assert A.shape == B.shape
n, step = A.shape[0], int(block_s * fs)
nd = 0
for s in range(0, n, step):
    x, y = np.asarray(A[s:s + step]), np.asarray(B[s:s + step])
    d = x != y
    if d.any():
        nd += 1
        ch = np.flatnonzero(d.any(axis=0))
        big = int(np.abs(x.astype(np.int32) - y.astype(np.int32)).max())
        print(f"block at frame {s} ({s / fs:.0f} s): {int(d.sum())} samples differ on {ch.size} channels, largest {big} counts")
print(f"{nd} of {-(-n // step)} blocks of {block_s:.0f} s differ; {n} frames, {nch} channels")
