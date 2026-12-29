"""Exact solve for the middle factors of a <2,m,n> scheme whose outer factors are given.
Xs[t] is the flat 2 x m matrix A_t (index i*m+j), Ys[t] the flat n x 2 matrix C_t (index k*2+i).
Finds B_t with sum_t A_t (x) B_t (x) C_t = <2,m,n> by Gaussian elimination over Q."""
from fractions import Fraction

def exact_scheme(Xs, Ys, m, n):
    DX, DY = 2 * m, 2 * n; D = DX * DY; r = len(Xs)
    A = [[Fraction(int(Xs[t][a] * Ys[t][b])) for t in range(r)] for a in range(DX) for b in range(DY)]     # D x r
    Fm = [[0] * (m * n) for _ in range(D)]     # targets: column (j,k) = e_(0,j) (x) e_(k,0) + e_(1,j) (x) e_(k,1)
    for j in range(m):
        for k in range(n): Fm[(0 * m + j) * DY + (k * 2 + 0)][j * n + k] = 1; Fm[(1 * m + j) * DY + (k * 2 + 1)][j * n + k] = 1
    aug = [A[d] + [Fraction(Fm[d][c]) for c in range(m * n)] for d in range(D)]
    piv = []; row = 0
    for c in range(r):
        p = next((i for i in range(row, D) if aug[i][c] != 0), None)
        if p is None: continue
        aug[row], aug[p] = aug[p], aug[row]; f = aug[row][c]; aug[row] = [x / f for x in aug[row]]
        for i in range(D):
            if i != row and aug[i][c] != 0: g = aug[i][c]; aug[i] = [x - g * y for x, y in zip(aug[i], aug[row])]
        piv.append(c); row += 1
    assert all(all(x == 0 for x in aug[i][r:]) for i in range(row, D)), 'inconsistent: the design is not complete'
    Vs = [[Fraction(0)] * (m * n) for _ in range(r)]
    for i, c in enumerate(piv): Vs[c] = aug[i][r:]
    U = [[Fraction(int(v)) for v in Xs[t]] for t in range(r)]; W = [[Fraction(int(v)) for v in Ys[t]] for t in range(r)]
    keep = [i for i in range(r) if any(Vs[i])]     # products whose middle factor is zero are dropped
    return [U[i] for i in keep], [Vs[i] for i in keep], [W[i] for i in keep]
