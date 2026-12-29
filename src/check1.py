"""Checker no. 1 on a plain scheme file: exact tensor accumulation.  Usage: check1.py scheme.plain.txt"""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from scheme_io import load_plain, residual, ring
(n, m, p), U, V, W = load_plain(sys.argv[1]); res = residual(U, V, W, n, m, p)
print('checker1: %dx%dx%d rank %d ring %s : nonzero residual entries %d => %s' % (n, m, p, len(U), ring(U, V, W), len(res), 'VALID' if not res else 'INVALID'))
sys.exit(0 if not res else 3)
