"""circus-omp as released in spikeinterface 0.105.4, without LocOMP, stock and with atoms under 0.25 left out of the
peak search.

The release's CircusOMPPeeler is read from the 0.105.4 checkout (RELEASE); apart from formatting it equals upstream
main's at ba38e4d83 (2026-12-02) but for one line that sets ``selection`` before the loop. ``CircusOMPRelease`` is it
unchanged. ``CircusOMPReleaseUnblocked`` sets the scalar products of atoms whose amplitude estimate is not over 0.25
to 0 before the argmax over templates and the maximum filter, as omp_masked.CircusOMPUnblocked does on the pin.
``register()`` adds them to SpikeInterface's ``matching_methods`` as "circus-omp-release" and
"circus-omp-release-unblocked". Worker processes must be able to import this module.
"""
import importlib.util
import inspect
import os
import sys
import textwrap

RELEASE = os.path.expanduser("~/projects/spikeinterface-0.105.4/src/spikeinterface/sortingcomponents/matching/circus.py")
NAME = "spikeinterface.sortingcomponents.matching.circus_release_0105"

if NAME not in sys.modules:
    _spec = importlib.util.spec_from_file_location(NAME, RELEASE)
    _mod = importlib.util.module_from_spec(_spec)
    sys.modules[NAME] = _mod
    _spec.loader.exec_module(_mod)
release = sys.modules[NAME]

ARGMAX = """            best_cluster_inds = np.argmax(scalar_products, axis=0, keepdims=True)
            products = np.take_along_axis(scalar_products, best_cluster_inds, axis=0)
"""
UNBLOCKED = """            eligible = np.where(scalar_products > selection_sps, scalar_products, np.float32(0))
            best_cluster_inds = np.argmax(eligible, axis=0, keepdims=True)
            products = np.take_along_axis(eligible, best_cluster_inds, axis=0)
"""
LOOP = """        while do_loop:
"""
LOOP_SPS = """        selection_sps = (0.25 * self.norms)[:, np.newaxis]
""" + LOOP


def _unblocked_compute_matching():
    src = inspect.getsource(release.CircusOMPPeeler.compute_matching)
    if src.count(ARGMAX) != 1 or src.count(LOOP) != 1 or src.count("> 0.25") != 1:
        raise ImportError("the release's circus-omp selection is not the one omp_release patches")
    ns = {}
    exec(textwrap.dedent(src.replace(ARGMAX, UNBLOCKED).replace(LOOP, LOOP_SPS)), vars(release), ns)  # noqa: S102
    return ns["compute_matching"]


class CircusOMPRelease(release.CircusOMPPeeler):
    pass


class CircusOMPReleaseUnblocked(release.CircusOMPPeeler):
    compute_matching = _unblocked_compute_matching()


def register() -> None:
    from spikeinterface.sortingcomponents.matching.method_list import matching_methods

    matching_methods["circus-omp-release"] = CircusOMPRelease
    matching_methods["circus-omp-release-unblocked"] = CircusOMPReleaseUnblocked
