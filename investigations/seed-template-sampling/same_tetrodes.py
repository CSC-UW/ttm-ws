"""Tetrodes whose seed templates are bit-identical in two banks. args: a.npz b.npz"""
import sys, numpy as np
from ttm import carry as cr
a, b = cr.Bank.load(sys.argv[1]), cr.Bank.load(sys.argv[2])
same = [g for g in range(16) if np.array_equal(a.T[a.group == g], b.T[b.group == g])]
print("identical:", [f"TT{g+1}" for g in same])
print("different:", [f"TT{g+1} ({(a.group == g).sum()} -> {(b.group == g).sum()} units)" for g in range(16) if g not in same])
