"""Turn a design file (output of design2, complete) into an exact scheme: build (A, C), solve B over Q,
verify with checker 1, save plain file for checker 2.  Usage: design_build.py design.txt out_plain.txt"""
import os, sys; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); from scheme_io import residual, ring, save_plain; from exact import exact_scheme
L = [l for l in open(sys.argv[1]).read().split('\n') if l.strip() and not l.startswith('#')]; Lf = [l for l in L if l.startswith('F')]; L = [l for l in L if not l.startswith('F')] + Lf; m, n, c0, c1, c2, ne = map(int, L[0].split()); cnt = [c0, c1, c2]
AL = [[(1, 0), (1, -1)], [(0, 1), (1, -1)], [(1, 0), (0, 1)]]; GA = [[(1, 1), (0, 1)], [(1, 1), (1, 0)], [(1, 0), (0, 1)]]
pts = [[], [], []]; i = 1
for c in range(3):
    for q in range(cnt[c]): v = list(map(int, L[i].split())); pts[c].append((v[:m], v[m:])); i += 1
Xs, Ys = [], []
for c in range(3):
    for x, y in pts[c]:
        for h in range(2): Xs.append(tuple(AL[c][h][r] * x[j] for r in range(2) for j in range(m))); Ys.append(tuple(GA[c][h][r] * y[k] for k in range(n) for r in range(2)))
if L[i].strip() == 'G':   # general bridge list: cP iP cQ iQ twist sign
    for q in range(ne):
        cP, iP, cQ, iQ, tw, sg = map(int, L[i + 1 + q].split()); (xP, yP), (xQ, yQ) = pts[cP][iP], pts[cQ][iQ]; sa = -1 if sg & 1 else 1; sc = -1 if sg & 2 else 1
        Xs.append(tuple(xP) + tuple(sa * v for v in xQ)); c0, c1 = (yP, yQ) if tw else (yQ, yP); Ys.append(tuple(z for k in range(n) for z in (c0[k], sc * c1[k])))
else:
    for q in range(ne):
        a, b, sg = map(int, L[i + q].split()); (xP, yP), (xQ, yQ) = pts[0][a], pts[1][b]; sa = -1 if sg & 1 else 1; sc = -1 if sg & 2 else 1
        Xs.append(tuple(xP) + tuple(sa * v for v in xQ)); Ys.append(tuple(z for k in range(n) for z in (yQ[k], sc * yP[k])))
for l in L:
    if l.startswith('F'):
        v = list(map(int, l.split()[1:])); Xs.append(tuple(v[:2 * m])); Ys.append(tuple(v[2 * m:]))
U, V, W = exact_scheme(Xs, Ys, m, n); res = residual(U, V, W, 2, m, n)
print('design -> scheme 2x%dx%d rank %d ring %s, checker-1 residual entries %d' % (m, n, len(U), ring(U, V, W), len(res)))
if not res: save_plain(sys.argv[2], (2, m, n), U, V, W)
