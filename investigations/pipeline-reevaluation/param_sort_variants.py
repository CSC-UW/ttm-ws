"""param_sort.py with two carry variants available: ``--method circus-omp-gated`` (omp_gated.py) and
``--retire N,K,M`` (retire_units.py), which this script takes out of the arguments before param_sort.py reads them.
    ~/projects/ttm-ws/.venv/bin/python param_sort_variants.py carry --method circus-omp-gated --retire 100,2,6 ...
"""
import sys

import omp_gated
import param_sort
import retire_units

if __name__ == "__main__":
    argv = sys.argv[1:]
    omp_gated.register()
    if "--retire" in argv:
        i = argv.index("--retire")
        n, k, m = (int(v) for v in argv[i + 1].split(","))
        del argv[i:i + 2]
        print(f"retire: N {n}, K {k}, M {m}", flush=True)
        retire_units.register(n, k, m)
    param_sort.main(argv)
