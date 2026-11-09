"""Wobble with its fitted amplitude as the output amplitude.

SpikeInterface's ``WobbleMatch.compute_matching`` (0.105.4, with or without the
fix of branch ``wobble-consistent-objective``) fits a scale per spike and then
writes ``|trace|`` at the spike's largest channel into ``amplitude``. The carry
admits and peels spikes by the fit amplitude relative to the template, so
``WobbleScaled`` is the same method with the one assignment changed to the
fitted scales. The method source is taken from the installed module, so the
class follows whichever spikeinterface tree is on the path.
"""

from __future__ import annotations

import inspect
import textwrap

from spikeinterface.sortingcomponents.matching import wobble as _wb
from spikeinterface.sortingcomponents.matching.method_list import matching_methods

_OLD = 'spikes["amplitude"] = amplitudes'
_NEW = 'spikes["amplitude"] = scalings'

_src = textwrap.dedent(inspect.getsource(_wb.WobbleMatch.compute_matching))
assert _src.count(_OLD) == 1, "wobble.compute_matching changed; check the amplitude assignment"
_ns: dict = {}
exec(compile(_src.replace(_OLD, _NEW), _wb.__file__, "exec"), _wb.__dict__, _ns)


class WobbleScaled(_wb.WobbleMatch):
    compute_matching = _ns["compute_matching"]


FIXED = hasattr(_wb, "_JointFit")
matching_methods["wobble-scaled"] = WobbleScaled
