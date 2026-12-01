"""``ttm-sort`` with other CarryParams defaults (``--set key=value``, repeatable), and peel registered when
``--method`` names a peel matcher (peel_matcher.py; its sources are copied into the run directory).
carry_params.json records the parameters the run used.
    ~/projects/ttm-ws/.venv/bin/python param_sort.py carry --set cos_floor=0 --set blend=0 --method peel-e8 ...
"""
import argparse
import dataclasses
import sys

from ttm import carry as cr
from ttm.cli import sort
from ttm.cli._common import add_experiment_args, experiment_from_args


def value(field, text):
    t = field.type if isinstance(field.type, str) else getattr(field.type, "__name__", str(field.type))
    if text.lower() == "none":
        return None
    if "bool" in t:
        return text.lower() in ("1", "true", "yes")
    if "int" in t and "float" not in t:
        return int(text)
    if "float" in t:
        return float(text)
    return text


def patch(sets):
    fields = {f.name: f for f in dataclasses.fields(cr.CarryParams)}
    over = {}
    for s in sets:
        k, v = s.split("=", 1)
        if k not in fields:
            raise SystemExit(f"no CarryParams field {k}")
        over[k] = value(fields[k], v)
    base = cr.CarryParams
    new = dataclasses.make_dataclass(
        "CarryParams", [(k, fields[k].type, dataclasses.field(default=v)) for k, v in over.items()], bases=(base,),
        frozen=True)
    new.__module__ = base.__module__
    cr.CarryParams = new
    return over


def main(argv=None) -> None:
    argv = list(sys.argv[1:] if argv is None else argv)
    ap = argparse.ArgumentParser(add_help=False)
    add_experiment_args(ap)
    ap.add_argument("--run", default="main")
    ap.add_argument("--set", action="append", default=[])
    ap.add_argument("--method", default=None)
    a, _ = ap.parse_known_args(argv)
    rest = []
    skip = False
    for i, t in enumerate(argv):
        if skip:
            skip = False
            continue
        if t == "--set":
            skip = True
            continue
        rest.append(t)
    over = patch(a.set)
    print(f"CarryParams overrides: {over}", flush=True)
    if a.method and a.method.startswith("peel"):
        import peel_matcher

        run_dir = experiment_from_args(a).sorting_dir(a.run, subdir="sortings_carry")
        print(f"peel ({a.method}) from {peel_matcher.DESIGN}: {peel_matcher.snapshot(run_dir, a.method)}", flush=True)
        peel_matcher.register()
    sort.main(rest)


if __name__ == "__main__":
    main()
