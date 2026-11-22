"""``ttm-sort`` with peel registered as a matcher (``--method peel-e0`` or ``peel-e8``, peel_matcher.py).

    PYTHONPATH=$PWD:$PEEL_DESIGN:$PEEL_DESIGN/peel_speed NUMBA_CACHE_DIR=... \\
        OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1 \\
        ~/projects/ttm-ws/.venv/bin/python peel_sort.py STAGE --subject S --experiment E --run R --method peel-e0 ...

Peel's source files are copied into the run directory (peel_src/, with md5.txt) before the stages run.
"""
import argparse
import sys

import peel_matcher
from ttm.cli import sort
from ttm.cli._common import add_experiment_args, experiment_from_args


def main(argv=None) -> None:
    argv = sys.argv[1:] if argv is None else argv
    ap = argparse.ArgumentParser(add_help=False)
    add_experiment_args(ap)
    ap.add_argument("--run", default="main")
    a, _ = ap.parse_known_args(argv)
    run_dir = experiment_from_args(a).sorting_dir(a.run, subdir="sortings_carry")
    md5 = peel_matcher.snapshot(run_dir)
    print(f"peel from {peel_matcher.DESIGN}: {md5}", flush=True)
    peel_matcher.register()
    sort.main(argv)


if __name__ == "__main__":
    main()
