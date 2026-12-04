"""circus-omp leaving atoms under its selection threshold out of the peak search.

In each pass the pinned circus-omp takes, at each sample, the template with the largest scalar product, keeps the
samples where that product is the largest within the vicinity (a maximum filter over time, across all templates and
channels), and selects those whose amplitude estimate is over the threshold: 0.25, or with
``select_within_bounds=True`` (fork commit 05ac652df) the larger of 0.25 and the template's lower bound. A peak under
the threshold is never selected and subtracted, so as long as nothing near it changes it stays the maximum of its
neighbourhood and suppresses the peaks there in every later pass.

Here the scalar products of the atoms under the threshold are set to 0 before the argmax over templates and the
maximum filter, so a sample's best template is the best of those over the threshold. ``CircusOMPMasked`` does this
only with ``select_within_bounds=True`` (threshold max(0.25, lower bound)); with False it is the pin's circus-omp.
``CircusOMPUnblocked`` does it always, so with ``select_within_bounds=False`` it is the pin's circus-omp with the
0.25 threshold applied before the peak search. The rest is the pinned code, read from the installed spikeinterface
at import. ``register()`` adds them to SpikeInterface's ``matching_methods`` as "circus-omp-masked" and
"circus-omp-unblocked". Worker processes must be able to import this module.

It patches the pin at fork commit 05ac652df and raises ImportError on later pins. From c8d111d22 (2026-12-04) the
pin's own ``select_within_bounds=True`` is the masked selection (identical spikes on 20 s of t45s45's window 5), so
the scripts that import this module need the pin at 05ac652df to run as they did.
"""
import inspect
import textwrap

from spikeinterface.sortingcomponents.matching import circus

ARGMAX = """            best_cluster_inds = np.argmax(scalar_products, axis=0, keepdims=True)
            products = np.take_along_axis(scalar_products, best_cluster_inds, axis=0)
"""
MASKED = """            if self.select_within_bounds or self.mask_always:
                eligible = np.where(scalar_products > selection_sps, scalar_products, np.float32(0))
                best_cluster_inds = np.argmax(eligible, axis=0, keepdims=True)
                products = np.take_along_axis(eligible, best_cluster_inds, axis=0)
            else:
                best_cluster_inds = np.argmax(scalar_products, axis=0, keepdims=True)
                products = np.take_along_axis(scalar_products, best_cluster_inds, axis=0)
"""
THRESHOLD = """            selection_threshold = np.maximum(0.25, min_amplitude[:, 0])
"""
THRESHOLD_SPS = THRESHOLD + """        selection_sps = (np.broadcast_to(selection_threshold, self.norms.shape) * self.norms)[:, np.newaxis]
"""


def _masked_compute_matching():
    src = inspect.getsource(circus.CircusOMPPeeler.compute_matching)
    if src.count(ARGMAX) != 1 or src.count(THRESHOLD) != 1:
        raise ImportError("circus-omp's selection is not the one omp_masked patches")
    src = textwrap.dedent(src.replace(ARGMAX, MASKED).replace(THRESHOLD, THRESHOLD_SPS))
    ns = {}
    exec(src, vars(circus), ns)  # noqa: S102
    return ns["compute_matching"]


class CircusOMPMasked(circus.CircusOMPPeeler):
    mask_always = False
    compute_matching = _masked_compute_matching()


class CircusOMPUnblocked(CircusOMPMasked):
    mask_always = True


def register() -> None:
    from spikeinterface.sortingcomponents.matching.method_list import matching_methods

    matching_methods["circus-omp-masked"] = CircusOMPMasked
    matching_methods["circus-omp-unblocked"] = CircusOMPUnblocked
