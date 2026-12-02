"""circus-omp with its selection held to the amplitude bounds, as a matcher of the carry.

The pinned circus-omp selects, at each time, the template with the largest projection when its amplitude estimate
is over 0.25, whatever the amplitude bounds, which only set when it stops and which fits it returns.
``CircusOMPGated`` selects a template only when its amplitude estimate is over max(0.25, its lower bound); the rest
of circus-omp is the pinned code, read from the installed spikeinterface at import. ``register()`` adds it to
SpikeInterface's ``matching_methods`` as "circus-omp-gated" and has ``ttm.carry.match_window`` pass it the carry's
amplitude bounds as it does circus-omp's. This module must be importable by worker processes (on PYTHONPATH).
"""
import inspect
import textwrap

from spikeinterface.sortingcomponents.matching import circus

STOCK_LINE = "cond_1 = products[0] / self.norms[best_cluster_inds[0]] > 0.25"
GATED_LINE = ("cond_1 = products[0] / self.norms[best_cluster_inds[0]] > "
              "np.maximum(0.25, min_amplitude[best_cluster_inds[0], 0])")


def _gated_compute_matching():
    src = textwrap.dedent(inspect.getsource(circus.CircusOMPPeeler.compute_matching))
    if src.count(STOCK_LINE) != 1:
        raise ImportError("circus-omp's selection line is not the one omp_gated patches")
    ns = {}
    exec(src.replace(STOCK_LINE, GATED_LINE), vars(circus), ns)  # noqa: S102
    return ns["compute_matching"]


class CircusOMPGated(circus.CircusOMPPeeler):
    compute_matching = _gated_compute_matching()


def register() -> None:
    from spikeinterface.core.node_pipeline import run_node_pipeline
    from spikeinterface.sortingcomponents.matching.method_list import matching_methods
    from ttm import carry as cr
    from ttm.matching import PerGroupMatching

    matching_methods["circus-omp-gated"] = CircusOMPGated

    def match_window(recording, bank, amplitudes, params, *, n_jobs):
        kw = {"amplitudes": amplitudes} if params.method in ("circus-omp", "circus-omp-gated") else {}
        node = PerGroupMatching(recording, bank.templates(recording, params.nbefore), method=params.method, **kw)
        spikes = run_node_pipeline(recording, [node], {"n_jobs": n_jobs, "chunk_duration": "1s",
                                                       "progress_bar": False},
                                   job_name="per-tetrode matching", squeeze_output=True, names=["spikes"])
        node.clean()
        return spikes

    match_window.__doc__ = cr.match_window.__doc__
    cr.match_window = match_window
