# A design engine for 2xMxN matrix multiplication schemes

A small search program that builds matrix multiplication schemes for <2,m,n> from "points" and
"bridges", an exact builder that turns a finished design into a scheme with rational coefficients, and
two independent exact checkers. Included are the designs it found from random starts and the schemes
built from them.

## What it does, exactly

Every scheme produced here has this shape. A product is (A, B, C) with A a 2 x m matrix and C an
n x 2 matrix; B (m x n) is not designed, it is the solution of a linear system.

- A point (x, y, colour), x in {-1,0,1}^m, y in {-1,0,1}^n, gives TWO products A = x (x) alpha,
  C = y (x) gamma for the two pairs (alpha, gamma) of its colour:
  I: ((1,0),(1,1)) and ((1,-1),(0,1)); II: ((0,1),(1,1)) and ((1,-1),(1,0));
  III: ((1,0),(1,0)) and ((0,1),(0,1)).
- A bridge joins a colour-I point P and a colour-II point Q and gives ONE product
  A = xP (x) e0 + sa xQ (x) e1, C = yQ (x) e0 + sc yP (x) e1, with signs sa, sc.
- A design is complete when all mn target directions lie in the span of the A (x) C. Then B follows by an
  exact solve over Q, and with P points whose own directions are independent the scheme has mn + P
  products.

`src/design2.cpp` anneals over the points only; every bridge that passes a linear test (rank mod 65521)
is used. `src/design3.cpp` is a wider class with six colours and bridges between any two points.
`src/design_build.py` and `src/design_build3.py` rebuild the scheme exactly (Python fractions) from a
design file. The modular rank is only a search heuristic: a scheme counts only after the exact rebuild
and both checkers.

This structure was read off the published scheme files of A. Orly; it is our reconstruction, not his
description. No method write-up or generator code of his was available to us.

## Results: schemes built from random starts

All ranks below are EQUAL to or above the published values. None is below.

| Shape | Rank built here | Published rank | Points | Design file (in `designs/`) | Engine |
|---|---|---|---|---|---|
| 2x5x5 | 40 | 40 | 15 | `p2x5x5_40c_s1`, `z2x5x5_c40_s1`, `_s2`, `_s3` | design2 |
| 2x5x5 | 40 | 40 | 15 | `q2x5x5_c40_s23094`, `v2x5x5_c40_s30844` | design3 |
| 2x5x5 | 40 | 40 | 15 | `live_2x5x5_s1` | design2 |
| 2x5x6 | 47 | 47 | 17 | `live_2x5x6_s1` | design2 |
| 2x6x6 | 56 | 56 | 20 | `w2x6x6_scratch20_s53`, `live_2x6x6_s1` | design2 |
| 2x6x7 | 65 | 65 | 23 | `w2x6x7_scratch23_s52` | design2 |
| 2x5x9 | 71 | 71 | 26 | `s2x5x9_c71_s4738` | design2 |
| 2x5x9 | 72 | 71 | 27 | `w2x5x9_scratch27_s51` | design2 |

Published ranks are the `Q` column of the rank table in
https://github.com/dronperminov/FastMatrixMultiplication (`docs/ranks.md` at commit
acc86862eef69fc63df4fdbf93be3dc3d5bf0b0c).

The three `live_*` designs were produced while preparing this repository, with the source as shipped:
`design2 anneal 5 5 5 5 5 1 20000000 1.0`, `design2 anneal 5 6 6 6 5 1 2000000000 1.0` and
`design2 anneal 6 6 7 6 7 1 2000000000 1.0` (2 s, 35 s and 31 s on one core). The other designs come from
earlier runs with earlier builds of the same programs; their logs are included, their exact command
lines were not kept. With the shipped source, seed 1 and a limit of 170 s, 2x5x7 (20 points), 2x6x7
(23), 2x5x8 (23) and 2x5x9 (26) each stopped one target short; the earlier 2x6x7 and 2x5x9 results were
not reproduced in that time.

For each name there are three files: `NAME.txt` (the design), `NAME.log` (the search log of the run that
found it) and `NAME.plain.txt` (the exact scheme). Both checker outputs for every scheme are recorded in
`VERIFY-OUTPUT.md` and are reproduced by `./verify.sh`.

## What it does not do

- No rank below the published values so far, on any shape.
- With one point fewer than in the table (which would give a rank one below the published value) every
  run stopped one or two target directions short: 2x5x5, 2x5x6, 2x5x7, 2x5x8, 2x6x6, 2x6x7, 2x5x9,
  2x5x10, 2x4x14, also with a free rank-two product allowed, and also in the six-colour class
  (2x5x5 with 14 points: one target short in every run). Those runs and logs are not in this repository.
- The searches are heuristic. A failed search shows nothing about whether a lower-rank design exists.
- It only covers the first dimension 2 and this one family of designs.
- The coefficients of the middle factors come out rational; most schemes here are not integer schemes
  (see the `ring` field in the checker output).
- `design3` has no evaluation mode; its designs are checked through the exact rebuild only.

## Build and verify

Needs a C++17 compiler and Python 3 (standard library only). About 15 seconds on one core.

    ./verify.sh

It compiles the three programs and then, for every design: re-evaluates it in the engine, rebuilds the
exact scheme and compares it byte for byte with the shipped one, and runs both checkers on the shipped
scheme. Then a negative control (a scheme with one coefficient changed is rejected by both checkers) and
one live search from a random start (2x5x5, seed 1, a few seconds), rebuilt and checked the same way,
and the 2x2x2 case.
Expected last line: `RESULT: ALL CHECKS PASSED`.

The two checkers:

- `src/check1.py` (checker 1): accumulates sum_t U_t (x) V_t (x) W_t exactly and subtracts the matrix
  multiplication tensor.
- `src/check2.cpp` (checker 2): runs the scheme as an algorithm, in exact rational arithmetic, on all
  pairs of basis matrices (complete, since the map is bilinear) and on 200 random integer inputs.

## Run a search yourself

    c++ -O2 -std=c++17 -o design2 src/design2.cpp
    c++ -O2 -std=c++17 -o check2  src/check2.cpp
    # 2 x m x n, numbers of colour-I / II / III points, seed, iterations, start temperature, output
    ./design2 anneal 6 6 7 6 7 1 2000000000 1.0 my_2x6x6.txt
    python3 src/design_build.py my_2x6x6.txt my_2x6x6.plain.txt
    python3 src/check1.py my_2x6x6.plain.txt && ./check2 my_2x6x6.plain.txt

`design2 eval FILE` reports how many targets a design covers; `design2 drop FILE` tries removing each
point; `design2 prune FILE OUT` removes points greedily while the design stays complete.
`design3 anneal m n P seed iters T0 out [colours]` searches the six-colour class.

Design file (design2): first line `m n nI nII nIII nbridges`; one line `x y` per point; then `G` and one
line `colP iP colQ iQ twist sign` per bridge. Plain scheme file: first line `2 m n r`, then r lines with
the 2m + mn + 2n coefficients of U, V, W (index conventions in `src/scheme_io.py`).

`src/orly.py` and `src/orly_export.py` are optional tools that read a third-party scheme file (JSON with
keys n, u, v, w), classify its products and export its point-and-bridge design. They need `numpy`. No
third-party scheme or anything derived from one is in this repository.

## Sources and credit

- The point-and-bridge structure was read off scheme files published by A. Orly,
  https://github.com/avivorly/matmul-explicit-schemes, as collected in
  https://github.com/dronperminov/FastMatrixMultiplication (MIT licence). The published ranks 65 for
  2x6x7 and 71 for 2x5x9 are his.
- Rank table and scheme collection: A. Perminov, same repository, arXiv:2606.02480.
- FMM catalogue: https://fmm.univ-lille.fr (A. Sedoglavic).
- Strassen's 2x2x2 scheme is the smallest design of this kind: one bridge with its three points.
- 2 x m x n schemes of this general flavour go back to Hopcroft and Kerr (1971).

## Licence

MIT for the code, designs and schemes in this repository (see `LICENSE`). Third-party schemes are not
included.
