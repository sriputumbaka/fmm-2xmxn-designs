"""Orly-style designs for <2,m,n>.  A product is (A, B, C) with A a 2 x m matrix, C an n x 2 matrix; B is solved.
Design elements:
  point (x, y, colour c): two products  A = x (x) alpha, C = y (x) gamma  for the two (alpha, gamma) of colour c
  bridge (xP, yP, xQ, yQ): one product  A = -xP (x) e0 + xQ (x) e1,  C = -yQ (x) e0 + yP (x) e1
A design gives a scheme iff every target T_jk = sum_i e_{ij} (x) e_{ki} lies in the span of the A (x) C; B follows
by an exact linear solve.  This file: classify the products of a given scheme file (JSON with keys n, u, v, w),
rebuild the scheme from its (A, C) pairs only.  Usage: orly.py scheme.json [out_plain.txt]"""
import os, sys; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from fractions import Fraction
from scheme_io import load_json, residual, ring, save_plain
from exact import exact_scheme
import numpy as np
COL = {'I': [((1, 0), (1, 1)), ((1, -1), (0, 1))], 'II': [((0, 1), (1, 1)), ((1, -1), (1, 0))], 'III': [((1, 0), (1, 0)), ((0, 1), (0, 1))]}
def split_A(u, m):   # A[i*m+j] -> rows
    return [u[0:m], u[m:2*m]]
def split_C(w, n):   # W index k*2+i -> columns i
    return [[w[k * 2 + i] for k in range(n)] for i in range(2)]
def prop(v):  # normalise up to scalar
    l = next((x for x in v if x), None)
    return None if l is None else tuple(Fraction(x) / l for x in v)
def classify(u, w, m, n):
    r0, r1 = split_A(u, m); c0, c1 = split_C(w, n)
    def rank1(a, b):  # rows a,b proportional? return (dir, (alpha0, alpha1))
        pa, pb = prop(a), prop(b)
        if pa is None and pb is None: return None
        if pb is None: return pa, (1, 0)
        if pa is None: return pb, (0, 1)
        if pa == pb:
            la = next(x for x in a if x); lb = next(x for x in b if x); return pa, (1, Fraction(lb) / la)
        return None
    ra = rank1(r0, r1); rc = rank1(c0, c1)
    if ra and rc: return ('single', ra, rc)
    return ('bridge', (r0, r1), (c0, c1))
if __name__ == '__main__':
    fn = sys.argv[1]; d, U, V, W = load_json(fn); assert not residual(U, V, W, *d); _, m, n = d; from collections import Counter
    kinds = Counter(); singles = []; bridges = []
    for t, (u, w) in enumerate(zip(U, W)):
        c = classify(u, w, m, n)
        if c[0] == 'single':
            (x, al), (y, ga) = c[1], c[2]; kinds[(tuple(str(a) for a in al), tuple(str(g) for g in ga))] += 1; singles.append((t, x, al, y, ga))
        else: kinds['bridge'] += 1; bridges.append(t)
    print(fn.split('/')[-1], 'products', len(U)); 
    for k, v in sorted(kinds.items(), key=lambda kv: -kv[1]): print('  ', k, v)
    # rebuild the scheme from (A, C) only
    Xs = [tuple(int(x) if Fraction(x).denominator == 1 else x for x in u) for u in U]; Ys = [tuple(w) for w in W]
    den = lambda v: np.lcm.reduce([Fraction(x).denominator for x in v])
    Xi = [tuple(int(Fraction(x) * den(v)) for x in v) for v in Xs]; Yi = [tuple(int(Fraction(x) * den(v)) for x in v) for v in Ys]
    U2, V2, W2 = exact_scheme(Xi, Yi, m, n); res = residual(U2, V2, W2, 2, m, n)
    print('rebuilt from (A, C) pairs only: rank', len(U2), 'ring', ring(U2, V2, W2), 'checker-1 residual entries', len(res))
    if not res and len(sys.argv) > 2: save_plain(sys.argv[2], (2, m, n), U2, V2, W2)
