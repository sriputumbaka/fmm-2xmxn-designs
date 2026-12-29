// design3.cpp — wider design class for <2,m,n>.
// Point = (x, y, colour), colour in 0..5 = the six ways to write the 2x2 identity with A-row directions taken from
// {(1,0),(0,1),(1,1),(1,-1)} (colours 0,1,2 are Orly's I, II, III; colour 5 needs 1/2).  Each point = 2 products.
// Bridge candidates: every ordered pair of points (P,Q), A = xP e0 + sa xQ e1, C = (yQ, sc yP) or (yP, sc yQ).
// A bridge is used only if it is VALID (lies in W_P + L) — then it costs one product and adds one target direction.
// covered = dP + rank(valid bridges mod W_P); complete iff covered = mn; rank = 2P + mn - dP.
// Usage: design3 anneal m n P seed iters T0 out [ncolours=6]      (there is no eval mode in this program)
// File: "V2 m n P ne" / P lines "colour x.. y.." / ne lines "iP iQ twist sign"
#include <cstdio>
#include <cstdlib>
#include <cstdint>
#include <cmath>
#include <vector>
#include <string>
#include <algorithm>
typedef uint32_t u32; typedef uint64_t u64; static const u32 PR = 65521;
static u64 rs = 88172645463325252ULL; static inline u64 rnd() { rs ^= rs << 13; rs ^= rs >> 7; rs ^= rs << 17; return rs; }
static int m, n, D, NC = 6;
struct Pt { int c; int x[20], y[20]; };
static std::vector<Pt> pts;
static const int AL[6][2][2] = {{{1, 0}, {1, -1}}, {{0, 1}, {1, -1}}, {{1, 0}, {0, 1}}, {{1, 0}, {1, 1}}, {{0, 1}, {1, 1}}, {{1, 1}, {1, -1}}};
static const int GA[6][2][2] = {{{1, 1}, {0, 1}}, {{1, 1}, {1, 0}}, {{1, 0}, {0, 1}}, {{1, -1}, {0, 1}}, {{-1, 1}, {1, 0}}, {{1, 1}, {1, -1}}};
static inline u32 md(int v) { return (u32)(((v % (int)PR) + (int)PR) % (int)PR); }
static u32 inv(u32 a) { u32 r = 1, e = PR - 2; u64 b = a; while (e) { if (e & 1) r = (u32)((u64)r * b % PR); b = b * b % PR; e >>= 1; } return r; }
struct Ech { std::vector<std::vector<u32>> rows; std::vector<int> piv;
    bool red(std::vector<u32> &w) const { for (size_t q = 0; q < rows.size(); q++) { u32 f = w[piv[q]]; if (f) { const std::vector<u32> &rw = rows[q]; u32 g = PR - f; for (int i = piv[q]; i < D; i++) if (rw[i]) w[i] = (u32)((w[i] + (u64)g * rw[i]) % PR); } } for (int i = 0; i < D; i++) if (w[i]) return true; return false; }
    bool add(std::vector<u32> &w) { if (!red(w)) return false; int p = 0; while (!w[p]) p++; u32 iv = inv(w[p]); for (int i = p; i < D; i++) if (w[i]) w[i] = (u32)((u64)w[i] * iv % PR); rows.push_back(w); piv.push_back(p); return true; } };
static void atomAC(const int *A, const int *C, std::vector<u32> &v) { v.assign(D, 0); for (int a = 0; a < 2 * m; a++) if (A[a]) for (int c = 0; c < 2 * n; c++) if (C[c]) v[a * 2 * n + c] = md(A[a] * C[c]); }
static void ptatom(const Pt &P, int h, std::vector<u32> &v) { int A[40], C[40]; for (int i = 0; i < 2; i++) for (int j = 0; j < m; j++) A[i * m + j] = AL[P.c][h][i] * P.x[j]; for (int k = 0; k < n; k++) for (int i = 0; i < 2; i++) C[k * 2 + i] = GA[P.c][h][i] * P.y[k]; atomAC(A, C, v); }
static void bratom(const Pt &P, const Pt &Q, int sg, int tw, std::vector<u32> &v) { int A[40], C[40]; int sa = (sg & 1) ? -1 : 1, sc = (sg & 2) ? -1 : 1; for (int j = 0; j < m; j++) { A[j] = P.x[j]; A[m + j] = sa * Q.x[j]; } for (int k = 0; k < n; k++) { C[k * 2] = tw ? P.y[k] : Q.y[k]; C[k * 2 + 1] = sc * (tw ? Q.y[k] : P.y[k]); } atomAC(A, C, v); }
static void target(int j, int k, std::vector<u32> &v) { v.assign(D, 0); for (int i = 0; i < 2; i++) v[(i * m + j) * 2 * n + (k * 2 + i)] = 1; }
static int evaluate(int *dP = 0, std::vector<int> *chosen = 0) {
    Ech W; std::vector<u32> v, t; for (auto &P : pts) for (int h = 0; h < 2; h++) { ptatom(P, h, v); W.add(v); }
    int rp = W.rows.size(); Ech WL = W; for (int j = 0; j < m; j++) for (int k = 0; k < n; k++) { target(j, k, v); WL.add(v); }
    int dp = m * n + rp - (int)WL.rows.size(); if (dP) *dP = dp; int cov = dp; int Pn = pts.size();
    for (int a = 0; a < Pn && cov < m * n; a++) for (int b = 0; b < Pn && cov < m * n; b++) { if (a == b) continue; for (int tw = 0; tw < 2 && cov < m * n; tw++) { if (tw == 1 && b < a) continue; for (int sg = 0; sg < 4; sg++) {
                bratom(pts[a], pts[b], sg, tw, v); t = v; if (WL.red(t)) continue; if (W.add(v)) { cov++; if (chosen) { chosen->push_back(a); chosen->push_back(b); chosen->push_back(tw); chosen->push_back(sg); } if (cov >= m * n) break; } } } }
    return cov; }
static void save(const char *fn) { std::vector<int> ch; int dp; int cov = evaluate(&dp, &ch); FILE *f = fopen(fn, "w"); fprintf(f, "V2 %d %d %d %d\n", m, n, (int)pts.size(), (int)ch.size() / 4);
    for (auto &P : pts) { fprintf(f, "%d ", P.c); for (int j = 0; j < m; j++) fprintf(f, "%d ", P.x[j]); for (int k = 0; k < n; k++) fprintf(f, "%d ", P.y[k]); fprintf(f, "\n"); } for (size_t q = 0; q < ch.size() / 4; q++) fprintf(f, "%d %d %d %d\n", ch[4 * q], ch[4 * q + 1], ch[4 * q + 2], ch[4 * q + 3]); fprintf(f, "# covered %d of %d, rank %d\n", cov, m * n, 2 * (int)pts.size() + (int)ch.size() / 4); fclose(f); }
static void randpt(Pt &P) { P.c = rnd() % NC; for (int j = 0; j < m; j++) P.x[j] = 0; for (int k = 0; k < n; k++) P.y[k] = 0; int wx = 1 + rnd() % 3, wy = 1 + rnd() % 3; for (int q = 0; q < wx; q++) P.x[rnd() % m] = (rnd() & 1) ? 1 : -1; for (int q = 0; q < wy; q++) P.y[rnd() % n] = (rnd() & 1) ? 1 : -1; }
static bool zerov(const int *v, int k) { for (int i = 0; i < k; i++) if (v[i]) return false; return true; }
int main(int argc, char **argv) {
    if (argc < 3) return 1; std::string mode = argv[1];
    if (mode == "anneal") { m = atoi(argv[2]); n = atoi(argv[3]); int Pn = atoi(argv[4]); rs = strtoull(argv[5], 0, 10) * 0x9E3779B97F4A7C15ULL + 31337; long long iters = atoll(argv[6]); double T0 = atof(argv[7]); const char *out = argv[8]; if (argc > 9) NC = atoi(argv[9]); D = 4 * m * n;
        pts.resize(Pn); for (auto &P : pts) randpt(P); int cur = m * n - evaluate(), best = cur; double T = T0, tfloor = getenv("TFLOOR") ? atof(getenv("TFLOOR")) : 0.12;
        printf("2x%dx%d, %d points, %d colours (rank if complete: %d + dP slack); start deficit %d\n", m, n, Pn, NC, m * n + Pn, cur); fflush(stdout);
        for (long long it = 0; it < iters && cur > 0; it++) { u64 z = rnd(); int q = (z >> 24) % Pn; Pt old = pts[q]; Pt &P = pts[q]; int kind = (z >> 8) % 20;
            if (kind >= 9 && kind < 14 && Pn > 2) { // triangle completion across any colours
                const Pt &A1 = pts[rnd() % Pn], &A2 = pts[rnd() % Pn]; int s1 = (rnd() & 1) ? 1 : -1, s2 = (rnd() & 1) ? 1 : -1; bool okv = true;
                for (int j = 0; j < m; j++) { int t = A1.x[j] + s1 * A2.x[j]; if (t > 1 || t < -1) okv = false; P.x[j] = t; } for (int k = 0; k < n; k++) { int t = A1.y[k] + s2 * A2.y[k]; if (t > 1 || t < -1) okv = false; P.y[k] = t; }
                if (!okv || zerov(P.x, m) || zerov(P.y, n)) { P = old; continue; } if (rnd() & 1) P.c = rnd() % NC; }
            else if (kind < 14) { if ((z >> 40) & 1) { P.x[(z >> 44) % m] = (int)((z >> 50) % 3) - 1; if (zerov(P.x, m)) { P = old; continue; } } else { P.y[(z >> 44) % n] = (int)((z >> 50) % 3) - 1; if (zerov(P.y, n)) { P = old; continue; } } }
            else if (kind < 17) { P.c = (z >> 44) % NC; if (P.c == old.c) continue; } else randpt(P);
            int nw = m * n - evaluate();
            if (nw <= cur || (double)(rnd() >> 11) / 9007199254740992.0 < exp((cur - nw) / T)) { cur = nw; if (cur < best) { best = cur; printf("iter %lld deficit %d\n", it, cur); fflush(stdout); } } else P = old;
            T = std::max(tfloor, T * 0.9999); }
        if (cur == 0) { save(out); int dp; evaluate(&dp); printf("*** COMPLETE DESIGN: points %d, dP %d, rank %d, written to %s\n", Pn, dp, 2 * Pn + m * n - dp, out); return 0; }
        printf("end: best deficit %d\n", best); return 2; }
    return 1; }
