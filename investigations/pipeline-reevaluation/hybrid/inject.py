"""A recording with the donors' segments (cut.py) added to its traces."""
import numpy as np
from spikeinterface.preprocessing.basepreprocessor import BasePreprocessor, BasePreprocessorSegment


class InjectedRecording(BasePreprocessor):
    """``recording`` plus, on each donor's target channels, its segments at their start frames.

    ``files`` are the OUT/donors/<name>.npz written by cut.py (data in <name>.data.npy beside each, read
    memory-mapped); frames are the recording's own."""

    def __init__(self, recording, files, dtype="float32"):
        files = [str(f) for f in files]
        BasePreprocessor.__init__(self, recording, dtype=dtype)
        cid = [str(c) for c in recording.channel_ids]
        donors = []
        for f in files:
            z = np.load(f)
            donors.append(dict(start=z["start"], length=z["length"], offset=z["offset"],
                               ch=np.array([cid.index(str(c)) for c in z["channels"]]),
                               data=f[:-4] + ".data.npy", maxlen=int(z["length"].max()) if len(z["length"]) else 0))
        self.add_recording_segment(InjectedSegment(recording.segments[0], donors, np.dtype(dtype)))
        self._kwargs = dict(recording=recording, files=files, dtype=str(np.dtype(dtype)))


class InjectedSegment(BasePreprocessorSegment):
    def __init__(self, parent_segment, donors, dtype):
        BasePreprocessorSegment.__init__(self, parent_segment)
        self.donors, self.dtype, self._data = donors, dtype, {}

    def get_traces(self, start_frame, end_frame, channel_indices):
        x = self.parent_recording_segment.get_traces(start_frame, end_frame, slice(None)).astype(np.float32)
        for k, d in enumerate(self.donors):
            i0 = int(np.searchsorted(d["start"], start_frame - d["maxlen"], side="left"))
            i1 = int(np.searchsorted(d["start"], end_frame, side="left"))
            if i1 <= i0:
                continue
            if k not in self._data:
                self._data[k] = np.load(d["data"], mmap_mode="r")
            data = self._data[k]
            for i in range(i0, i1):
                s, n, o = int(d["start"][i]), int(d["length"][i]), int(d["offset"][i])
                a, b = max(s, start_frame), min(s + n, end_frame)
                if a < b:
                    x[a - start_frame : b - start_frame, d["ch"]] += data[o + a - s : o + b - s]
        if channel_indices is not None:
            x = x[:, channel_indices]
        return x.astype(self.dtype, copy=False)
