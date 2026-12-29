"""Exact scheme from a V2 design file (output of design3).  Usage: design_build3.py design.txt out_plain.txt"""
import os, sys; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); from scheme_io import residual, ring, save_plain; from exact import exact_scheme
L = [l for l in open(sys.argv[1]).read().split('\n') if l.strip() and not l.startswith('#')]; _, m, n, Pn, ne = L[0].split(); m, n, Pn, ne = int(m), int(n), int(Pn), int(ne)
AL = [[(1, 0), (1, -1)], [(0, 1), (1, -1)], [(1, 0), (0, 1)], [(1, 0), (1, 1)], [(0, 1), (1, 1)], [(1, 1), (1, -1)]]
GA = [[(1, 1), (0, 1)], [(1, 1), (1, 0)], [(1, 0), (0, 1)], [(1, -1), (0, 1)], [(-1, 1), (1, 0)], [(1, 1), (1, -1)]]
pts = []; Xs, Ys = [], []
for q in range(Pn):
    v = list(map(int, L[1 + q].split())); c, x, y = v[0], v[1:1 + m], v[1 + m:]; pts.append((x, y))
    for h in range(2): Xs.append(tuple(AL[c][h][r] * x[j] for r in range(2) for j in range(m))); Ys.append(tuple(GA[c][h][r] * y[k] for k in range(n) for r in range(2)))
for q in range(ne):
    a, b, tw, sg = map(int, L[1 + Pn + q].split()); (xP, yP), (xQ, yQ) = pts[a], pts[b]; sa = -1 if sg & 1 else 1; sc = -1 if sg & 2 else 1
    Xs.append(tuple(xP) + tuple(sa * v for v in xQ)); c0, c1 = (yP, yQ) if tw else (yQ, yP); Ys.append(tuple(z for k in range(n) for z in (c0[k], sc * c1[k])))
U, V, W = exact_scheme(Xs, Ys, m, n); res = residual(U, V, W, 2, m, n)
print('design -> scheme 2x%dx%d rank %d ring %s, checker-1 residual entries %d' % (m, n, len(U), ring(U, V, W), len(res)))
if not res: save_plain(sys.argv[2], (2, m, n), U, V, W)
