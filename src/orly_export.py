"""Export the point/bridge design of an Orly-type scheme file; optionally pad to a larger n.
Usage: orly_export.py scheme.json out_design.txt [new_n]"""
import os, sys; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); from orly import *
d, U, V, W = load_json(sys.argv[1]); _, m, n = d; N = int(sys.argv[3]) if len(sys.argv) > 3 else n
key2col = {((1, 0), (1, 1)): 0, ((0, 1), (1, 1)): 1, ((1, 0), (1, 0)): 2}; pts = [[], [], []]; nb = 0; other = 0; br = []
for u, w in zip(U, W):
    c = classify(u, w, m, n)
    if c[0] == 'single':
        (x, al), (y, ga) = c[1], c[2]
        try: k = (tuple(int(a) for a in al), tuple(int(g) for g in ga))
        except Exception: other += 1; continue
        if k in key2col:
            r0, r1 = split_A(u, m); c0, c1 = split_C(w, n); col = key2col[k]
            xv = [x_ for x_ in (r1 if col == 1 else r0)]; yv = list(c0)
            den = np.lcm.reduce([Fraction(t).denominator for t in xv + yv]); pts[col].append(([int(Fraction(t) * den) for t in xv], [int(Fraction(t) * den) for t in yv] + [0] * (N - n)))
        elif k not in (((1, -1), (0, 1)), ((1, -1), (1, 0)), ((0, 1), (0, 1))): other += 1
    else: br.append(c); nb += 1
print(sys.argv[1].split('/')[-1], 'points', [len(p) for p in pts], 'bridges', nb, 'unclassified singles', other, 'max |entry|', max(abs(t) for c in pts for x, y in c for t in x + y))
def can(v):
    l = next((x for x in v if x), 0); return tuple(int(-x) if l < 0 else int(x) for x in v)
PT = [{(can(x), can(y[:n])) for x, y in pts[c]} for c in range(2)]; fixed = []
for _, (r0, r1), (c0, c1) in br:
    if not ((can(r0), can(c1)) in PT[0] and (can(r1), can(c0)) in PT[1]):
        fixed.append(([int(t) for t in r0] + [int(t) for t in r1], [z for k in range(N) for z in ((int(c0[k]), int(c1[k])) if k < n else (0, 0))]))
print('  bridges outside the point-pair form (kept as fixed products):', len(fixed))
with open(sys.argv[2], 'w') as f:
    f.write('%d %d %d %d %d 0\n' % (m, N, len(pts[0]), len(pts[1]), len(pts[2])))
    for c in range(3):
        for x, y in pts[c]: f.write(' '.join(map(str, x + y)) + '\n')
    for A, C in fixed: f.write('F ' + ' '.join(map(str, A + C)) + '\n')
