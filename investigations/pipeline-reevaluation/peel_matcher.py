"""Peel as a matcher of the carry: ``register()`` adds "peel-e0" and "peel-e8" to SpikeInterface's
``matching_methods`` (template ends ramped over 0 or 8 samples; other settings peel_si's defaults), and, when
peelmatch is importable, "peelpkg-burg": the package with the noise fit signed off for a peel carry (Burg's
method on 60 pieces of 1 s spread over the window it is given, which the carry makes one window), ends ramped
over 8 samples, other settings the package's defaults; and "peelpkg-yw-spread", the same with the package's
default estimator in place of Burg's (a control that changes the pieces alone).

Peel is read, not copied, from PEEL_DESIGN (default ~/projects/spikeinterface-circus-omp-notes/wobble/design),
which must be on sys.path with its peel_speed/ folder so that worker processes can unpickle the matcher.
The spikes drop peel's ``confidence`` field, so they have the dtype the carry's per-tetrode matching expects.
"""
import hashlib
import os
import pathlib
import shutil

import numpy as np
from spikeinterface.sortingcomponents.matching.base import _base_matching_dtype

DESIGN = pathlib.Path(os.environ.get("PEEL_DESIGN",
                                     "~/projects/spikeinterface-circus-omp-notes/wobble/design")).expanduser()
SOURCES = (DESIGN / "peel_si.py", DESIGN / "peel_speed" / "peel_fast2.py")

from peel_si import PeelMatch  # noqa: E402

try:
    import peelmatch
except ImportError:
    peelmatch = None


class CarryPeel(PeelMatch):
    edge = 8

    def __init__(self, recording, templates, return_output=True, **kwargs):
        kwargs.setdefault("edge", self.edge)
        super().__init__(recording, templates, return_output=return_output, **kwargs)

    def get_dtype(self):
        return np.dtype(_base_matching_dtype)

    def compute_matching(self, traces, start_frame, end_frame, segment_index):
        s = super().compute_matching(traces, start_frame, end_frame, segment_index)
        out = np.zeros(len(s), dtype=_base_matching_dtype)
        for k in out.dtype.names:
            out[k] = s[k]
        return out


class CarryPeelE0(CarryPeel):
    edge = 0


class CarryPeelE8(CarryPeel):
    edge = 8


if peelmatch is not None:
    class CarryPeelPkgBurg(peelmatch.PeelMatch):
        def __init__(self, recording, templates, return_output=True, **kwargs):
            for k, v in (("edge", 8), ("ar_method", "burg"), ("ar_pieces", 60), ("confidence", False)):
                kwargs.setdefault(k, v)
            super().__init__(recording, templates, return_output=return_output, **kwargs)

    class CarryPeelPkgYwSpread(CarryPeelPkgBurg):
        def __init__(self, recording, templates, return_output=True, **kwargs):
            kwargs.setdefault("ar_method", "yule-walker")
            super().__init__(recording, templates, return_output=return_output, **kwargs)


def register() -> None:
    from spikeinterface.sortingcomponents.matching.method_list import matching_methods

    matching_methods["peel-e0"] = CarryPeelE0
    matching_methods["peel-e8"] = CarryPeelE8
    if peelmatch is not None:
        matching_methods["peelpkg-burg"] = CarryPeelPkgBurg
        matching_methods["peelpkg-yw-spread"] = CarryPeelPkgYwSpread


def snapshot(run_dir: pathlib.Path, method: str | None = None) -> dict:
    """Copy peel's two source files to ``run_dir/peel_src`` and return their md5s; refuses when a
    copy already there differs (a resumed run must use the same peel). For the "peelpkg-" methods,
    record instead peelmatch's version, location and the md5s of its source files."""
    out = pathlib.Path(run_dir) / "peel_src"
    out.mkdir(parents=True, exist_ok=True)
    if method and method.startswith("peelpkg-"):
        src = pathlib.Path(peelmatch.__file__).parent
        md5 = {f.name: hashlib.md5(f.read_bytes()).hexdigest() for f in sorted(src.glob("*.py"))}
        text = f"peelmatch {peelmatch.__version__} from {src}\n" + "".join(f"{v}  {k}\n" for k, v in md5.items())
        dst = out / "peelmatch.txt"
        if dst.exists() and dst.read_text() != text:
            raise RuntimeError(f"peelmatch changed since {dst} was written")
        dst.write_text(text)
        return md5
    md5 = {}
    for src in SOURCES:
        h = hashlib.md5(src.read_bytes()).hexdigest()
        dst = out / src.name
        if dst.exists() and hashlib.md5(dst.read_bytes()).hexdigest() != h:
            raise RuntimeError(f"{src} changed since {dst} was copied")
        shutil.copy2(src, dst)
        md5[src.name] = h
    (out / "md5.txt").write_text("".join(f"{v}  {k}\n" for k, v in md5.items()))
    return md5
