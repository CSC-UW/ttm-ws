"""An int16 recording with 1 count added to or taken from a random share of its samples, half each way,
computed as it is read: dither_binary.py's dither for a whole session, without a copy of the binary.
The dither of a sample depends only on the seed, its segment, frame and channel (bytes drawn per block
of BLOCK frames, over all channels), so any chunking reads the same traces. SHARE * 256 must be an
even integer under 256. Writes a JSON that ttm-sort's --binary reads with this directory on PYTHONPATH:
~/projects/ttm-ws/.venv/bin/python dither_recording.py SRC_BINARY OUT_JSON [--share 0.25] [--seed 0]"""
import argparse
import pathlib

import numpy as np
import spikeinterface as si
from spikeinterface.preprocessing.basepreprocessor import BasePreprocessor, BasePreprocessorSegment


class DitherRecording(BasePreprocessor):
    def __init__(self, recording, share=0.25, seed=0, block=4096):
        assert recording.get_dtype() == np.int16
        t = share * 256
        assert t == int(t) and int(t) % 2 == 0 and 0 < t < 256
        BasePreprocessor.__init__(self, recording, dtype=np.int16)
        n_ch = recording.get_num_channels()
        for k, parent in enumerate(recording._recording_segments):
            self.add_recording_segment(DitherSegment(parent, int(t), seed, k, block, n_ch))
        self._kwargs = dict(recording=recording, share=share, seed=seed, block=block)


class DitherSegment(BasePreprocessorSegment):
    def __init__(self, parent, t, seed, segment, block, n_ch):
        BasePreprocessorSegment.__init__(self, parent)
        self.t, self.seed, self.segment, self.block, self.n_ch = t, seed, segment, block, n_ch

    def dither(self, start, end):
        b0, b1 = start // self.block, (end - 1) // self.block
        n = self.block * self.n_ch
        u = np.concatenate([
            np.random.default_rng([self.seed, self.segment, k]).bit_generator.random_raw(-(-n // 8))
            .view(np.uint8)[:n].reshape(self.block, self.n_ch)
            for k in range(b0, b1 + 1)])[start - b0 * self.block:end - b0 * self.block]
        return 2 * (u < self.t // 2).view(np.int8) - (u < self.t).view(np.int8)

    def get_traces(self, start_frame, end_frame, channel_indices):
        start = 0 if start_frame is None else int(start_frame)
        end = self.get_num_samples() if end_frame is None else int(end_frame)
        x = self.parent_recording_segment.get_traces(start, end, slice(None))
        if end > start:
            d = self.dither(start, end)
            y = x + d
            if x.max() == 32767 or x.min() == -32768:
                y[(x == 32767) & (d == 1)] = 32767
                y[(x == -32768) & (d == -1)] = -32768
            x = y
        return x if channel_indices is None else x[:, channel_indices]


def main(a):
    rec = si.load(a.src)
    d = DitherRecording(rec, share=a.share, seed=a.seed)
    out = pathlib.Path(a.out)
    out.parent.mkdir(parents=True, exist_ok=True)
    d.dump_to_json(out)
    print(f"{out}: {d.get_num_frames()} frames, {d.get_num_channels()} channels, share {a.share}, seed {a.seed}")


if __name__ == "__main__":
    import dither_recording

    ap = argparse.ArgumentParser()
    ap.add_argument("src"); ap.add_argument("out")
    ap.add_argument("--share", type=float, default=0.25)
    ap.add_argument("--seed", type=int, default=0)
    dither_recording.main(ap.parse_args())
