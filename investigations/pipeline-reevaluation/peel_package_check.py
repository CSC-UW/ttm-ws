"""The peelmatch package against the design folder's peel_si on windows of finished peel carries, through
ttm.carry.match_window, and both against the fits each carry saved.

For each window: the bank the carry matched (bankin_wNN.npz, with its noise), the same binary recording object and
window slice as run_carry, and match_window run twice, with the run's method ("peel-e0" or "peel-e8", the design
folder's peel_si through peel_matcher.py) and with peelmatch.PeelMatch at the same edge without the confidence
field and with the design folder's noise fit (the first 60 s, ar_method="yule-walker", peelmatch's default up to
0.4.0). The two spike arrays are compared field by field, and each against the saved fits (frame, unit and the
matcher's amplitude a_matched, before the amplitude guard), sorted by frame and unit. The files behind both
implementations are printed with their md5s, the design ones must equal the run's peel_src/md5.txt, and the
package's must be other files. Needs PYTHONPATH with this folder, the design folder, its peel_speed/ and the
package's src/ (or the package installed), and NUMBA_CACHE_DIR.
~/projects/ttm-ws/.venv/bin/python peel_package_check.py RUN_DIR W [W ...]"""
import ast
import hashlib
import inspect
import json
import pathlib
import sys
import time

import llvmlite
import numba
import numpy as np
import peelmatch
import spikeinterface
from spikeinterface.sortingcomponents.matching.method_list import matching_methods

import peel_matcher
from ttm import carry as cr


def md5(p):
    return hashlib.md5(pathlib.Path(p).read_bytes()).hexdigest()


peel_matcher.register()


class PkgPeel(peelmatch.PeelMatch):
    edge = 8

    def __init__(self, recording, templates, return_output=True, **kw):
        kw.setdefault("edge", self.edge)
        kw.setdefault("confidence", False)
        kw.setdefault("ar_pieces", 1)
        kw.setdefault("ar_method", "yule-walker")
        super().__init__(recording, templates, return_output=return_output, **kw)


class PkgPeelE0(PkgPeel):
    edge = 0


class PkgPeelE8(PkgPeel):
    edge = 8


matching_methods["pkg-e0"], matching_methods["pkg-e8"] = PkgPeelE0, PkgPeelE8

run = pathlib.Path(sys.argv[1])
wins = [int(x) for x in sys.argv[2:]]
cp = json.load(open(run / "carry_params.json"))
inp = cp["inputs"]
method = cp["params"]["method"]
assert method in ("peel-e0", "peel-e8"), method
pkg_method = "pkg-" + method.split("-")[1]
assert matching_methods[method].edge == matching_methods[pkg_method].edge

design_si = pathlib.Path(inspect.getfile(peel_matcher.PeelMatch)).resolve()
design_kernel = pathlib.Path(peel_matcher.SOURCES[1]).resolve()
pkg_dir = pathlib.Path(peelmatch.__file__).resolve().parent
saved = dict(line.split()[::-1] for line in (run / "peel_src" / "md5.txt").read_text().splitlines())
print(f"numba {numba.__version__}, llvmlite {llvmlite.__version__}, numpy {np.__version__}, "
      f"spikeinterface {spikeinterface.__version__}, peelmatch {peelmatch.__version__}")
print(f"design: {design_si} {md5(design_si)}; {design_kernel} {md5(design_kernel)}")
print(f"package: {pkg_dir / 'matching.py'} {md5(pkg_dir / 'matching.py')}; {pkg_dir / 'kernel.py'} {md5(pkg_dir / 'kernel.py')}")
print(f"run {run.name}: method {method}; recorded sources {saved}")
assert md5(design_si) == saved["peel_si.py"] and md5(design_kernel) == saved["peel_fast2.py"]
assert pkg_dir not in (design_si.parent, design_kernel.parent)

drop = ast.literal_eval(inp["dropped_channels"]) if inp.get("dropped_channels") else []
W = np.load(inp["whitening"])["W"]
_, rec = cr._open(inp["binary"], W, drop)
fs = rec.get_sampling_frequency()
params = cr.CarryParams(**cp["params"])
wf = int(params.window_s * fs)
for w in wins:
    f_in = run / "carry" / f"bankin_w{w:02d}.npz"
    bank = cr.Bank.load(f_in)
    sigma = np.load(f_in)["sigma"]
    a, b = w * wf, min((w + 1) * wf, rec.get_num_frames())
    win = rec.frame_slice(a, b)
    out = {}
    for m in (method, pkg_method):
        p = cr.CarryParams(**{**cp["params"], "method": m})
        t0 = time.time()
        out[m] = cr.match_window(win, bank, cr.amplitude_bounds(bank, sigma, p), p, n_jobs=16)
        print(f"w{w:02d} {m}: {len(out[m]):,} spikes, {time.time() - t0:.0f} s", flush=True)
    if w == wins[0]:
        k = sys.modules["peel_fast2"].__file__
        print(f"kernel modules loaded: peel_fast2 {k} {md5(k)}; peelmatch.kernel {sys.modules['peelmatch.kernel'].__file__}")
        assert md5(k) == saved["peel_fast2.py"]
    x, y = out[method], out[pkg_method]
    assert x.dtype == y.dtype
    eq = {f: bool(np.array_equal(x[f], y[f])) for f in x.dtype.names}
    print(f"w{w:02d} design and package, fields equal: {eq}", flush=True)
    z = np.load(run / "carry" / f"spikes_w{w:02d}.npz")
    o0 = np.lexsort((z["unit"], z["frame"]))
    f0, u0, a0 = z["frame"][o0], z["unit"][o0], z["a_matched"][o0]
    for name, s in (("design", x), ("package", y)):
        fr = s["sample_index"].astype(np.int64) + a
        un = bank.ids[s["cluster_index"]]
        amp = s["amplitude"].astype(np.float64)
        o = np.lexsort((un, fr))
        same = len(fr) == len(f0)
        print(f"w{w:02d} {name} against the saved fits: {len(fr):,} and {len(f0):,} spikes; frame "
              f"{same and np.array_equal(fr[o], f0)}, unit {same and np.array_equal(un[o], u0)}, amplitude "
              f"{same and np.array_equal(amp[o], a0)}", flush=True)
