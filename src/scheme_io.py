"""Scheme files and exact checker no. 1 (tensor accumulation with fractions.Fraction).
Tensor convention: sum_t U[t][i*m+j] V[t][j*p+k] W[t][k*n+i] = matrix multiplication tensor <n,m,p>.
Plain format: first line "n m p r", then r lines with nm + mp + pn tokens "a" or "a/b" (U, V, W)."""
import json
from fractions import Fraction
from collections import defaultdict

def residual(U, V, W, n, m, p):
    """Dictionary of the nonzero entries of sum_t U_t (x) V_t (x) W_t - T, exact."""
    T = defaultdict(Fraction)
    for u, v, w in zip(U, V, W):
        un = [(x, Fraction(a)) for x, a in enumerate(u) if a]; vn = [(y, Fraction(b)) for y, b in enumerate(v) if b]; wn = [(z, Fraction(c)) for z, c in enumerate(w) if c]
        for x, a in un:
            for y, b in vn:
                ab = a * b
                for z, c in wn: T[(x, y, z)] += ab * c
    for i in range(n):
        for j in range(m):
            for k in range(p): T[(i * m + j, j * p + k, k * n + i)] -= 1
    return {k: v for k, v in T.items() if v}

def ring(U, V, W):
    xs = [Fraction(x) for M in (U, V, W) for r in M for x in r]
    if any(x.denominator != 1 for x in xs): return 'Q'
    return 'ZT' if all(abs(x) <= 1 for x in xs) else 'Z'

def save_plain(fn, dims, U, V, W):
    n, m, p = dims
    with open(fn, 'w') as f:
        f.write('%d %d %d %d\n' % (n, m, p, len(U)))
        for u, v, w in zip(U, V, W): f.write(' '.join(str(x) for x in list(u) + list(v) + list(w)) + '\n')

def load_plain(fn):
    L = open(fn).read().split('\n'); n, m, p, r = map(int, L[0].split()); U, V, W = [], [], []
    for line in L[1:1 + r]:
        t = [Fraction(x) for x in line.split()]; assert len(t) == n * m + m * p + p * n
        U.append(t[:n * m]); V.append(t[n * m:n * m + m * p]); W.append(t[n * m + m * p:])
    assert len(U) == r
    return (n, m, p), U, V, W

def load_json(fn):
    """JSON scheme files with keys n, u, v, w (used only by the optional tools for third-party files)."""
    d = json.load(open(fn)); n, m, p = d['n']
    F = lambda M: [[Fraction(str(x)) for x in row] for row in M]
    U, V, W = F(d['u']), F(d['v']), F(d['w'])
    if residual(U, V, W, n, m, p):   # other layout of w: row-major n x p
        W2 = [[row[i * p + k] for k in range(p) for i in range(n)] for row in W]
        if not residual(U, V, W2, n, m, p): W = W2
    return (n, m, p), U, V, W
