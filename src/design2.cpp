// design2.cpp — point-set search for Orly-style <2,m,n> designs.
// State: points (x, y, colour).  ALL bridges between colour-I and colour-II points (4 sign patterns each) are
// offered; linear algebra decides which help.  covered = dim(L ∩ W), W = span of all offered products' A (x) C.
// If covered = mn, a scheme exists with 2P + (mn - dP) products, dP = dim(L ∩ span(point products)).
// Modes:  eval file            : report covered / mn and the implied rank for the design in file
//         drop file            : try removing each single point
//         anneal m n nI nII nIII seed iters T0 out [init] : anneal the point vectors at fixed counts, objective mn - covered
//         prune file out       : remove points greedily while the design stays complete
// Environment: ALLB (bridge class 0/1/2), FROZEN=a,b,c (leading points per colour kept fixed), FREEF=k (k free
// rank-two products), TFLOOR (temperature floor).
// Output design format: see README (bridges chosen greedily, with signs), readable by src/design_build.py.
#include <cstdio>
#include <cstdlib>
#include <cstdint>
#include <cstring>
#include <cmath>
#include <vector>
#include <string>
#include <algorithm>
typedef uint32_t u32; typedef uint64_t u64; static const u32 PR = 65521;
static u64 rs = 88172645463325252ULL; static inline u64 rnd() { rs ^= rs << 13; rs ^= rs >> 7; rs ^= rs << 17; return rs; }
static int m, n, D, cnt[3];
struct Pt { int x[20], y[20]; };
static std::vector<Pt> pts[3]; static std::vector<std::vector<int>> fixedA, fixedC;
static const int AL[3][2][2] = {{{1, 0}, {1, -1}}, {{0, 1}, {1, -1}}, {{1, 0}, {0, 1}}}, GA[3][2][2] = {{{1, 1}, {0, 1}}, {{1, 1}, {1, 0}}, {{1, 0}, {0, 1}}};
static inline u32 md(int v) { return (u32)(((v % (int)PR) + (int)PR) % (int)PR); }
static u32 inv(u32 a) { u32 r = 1, e = PR - 2; u64 b = a; while (e) { if (e & 1) r = (u32)((u64)r * b % PR); b = b * b % PR; e >>= 1; } return r; }
struct Ech { std::vector<std::vector<u32>> rows; std::vector<int> piv;
    bool add(std::vector<u32> &w) { for (size_t q = 0; q < rows.size(); q++) { u32 f = w[piv[q]]; if (f) { const std::vector<u32> &rw = rows[q]; u32 g = PR - f; for (int i = piv[q]; i < D; i++) if (rw[i]) w[i] = (u32)((w[i] + (u64)g * rw[i]) % PR); } }
        int p = -1; for (int i = 0; i < D; i++) if (w[i]) { p = i; break; } if (p < 0) return false; u32 iv = inv(w[p]); for (int i = p; i < D; i++) if (w[i]) w[i] = (u32)((u64)w[i] * iv % PR); rows.push_back(w); piv.push_back(p); return true; } };
static void atomAC(const int *A, const int *C, std::vector<u32> &v) { v.assign(D, 0); for (int a = 0; a < 2 * m; a++) if (A[a]) for (int c = 0; c < 2 * n; c++) if (C[c]) v[a * 2 * n + c] = md(A[a] * C[c]); }
static void ptatom(int c, const Pt &P, int h, std::vector<u32> &v) { int A[40], C[40]; for (int i = 0; i < 2; i++) for (int j = 0; j < m; j++) A[i * m + j] = AL[c][h][i] * P.x[j]; for (int k = 0; k < n; k++) for (int i = 0; i < 2; i++) C[k * 2 + i] = GA[c][h][i] * P.y[k]; atomAC(A, C, v); }
static void bratom(const Pt &P, const Pt &Q, int sg, std::vector<u32> &v) { int A[40], C[40]; int sa = (sg & 1) ? -1 : 1, sc = (sg & 2) ? -1 : 1; for (int j = 0; j < m; j++) { A[j] = P.x[j]; A[m + j] = sa * Q.x[j]; } for (int k = 0; k < n; k++) { C[k * 2] = Q.y[k]; C[k * 2 + 1] = sc * P.y[k]; } atomAC(A, C, v); }
static void bratom2(const Pt &P, const Pt &Q, int sg, int tw, std::vector<u32> &v) { int A[40], C[40]; int sa = (sg & 1) ? -1 : 1, sc = (sg & 2) ? -1 : 1; for (int j = 0; j < m; j++) { A[j] = P.x[j]; A[m + j] = sa * Q.x[j]; } for (int k = 0; k < n; k++) { C[k * 2] = tw ? P.y[k] : Q.y[k]; C[k * 2 + 1] = sc * (tw ? Q.y[k] : P.y[k]); } atomAC(A, C, v); }
static int ALLB = 0;
static void target(int j, int k, std::vector<u32> &v) { v.assign(D, 0); for (int i = 0; i < 2; i++) v[(i * m + j) * 2 * n + (k * 2 + i)] = 1; }
// A bridge is VALID if its product lies in W_P + L (W_P = span of the point products): then it costs one product
// and can add one target direction.  covered = dP + rank(valid bridges modulo W_P), dP = dim(L ∩ W_P).
// If covered = mn the scheme has exactly 2P + (mn - dP) products.
static int evaluate(int *rankW = 0, int *dP = 0, std::vector<int> *chosen = 0) {
    Ech W; std::vector<u32> v; for (int c = 0; c < 3; c++) for (auto &P : pts[c]) for (int h = 0; h < 2; h++) { ptatom(c, P, h, v); W.add(v); }
    for (size_t q = 0; q < fixedA.size(); q++) { atomAC(fixedA[q].data(), fixedC[q].data(), v); W.add(v); }   // fixed extra products (cost one each)
    int rp = W.rows.size(); Ech WL = W; for (int j = 0; j < m; j++) for (int k = 0; k < n; k++) { target(j, k, v); WL.add(v); }
    int dp = m * n + rp - (int)WL.rows.size(); if (dP) *dP = dp; int cov = dp;
    if (!ALLB) { for (size_t i = 0; i < pts[0].size() && cov < m * n; i++) for (size_t j = 0; j < pts[1].size() && cov < m * n; j++) for (int sg = 0; sg < 4; sg++) { bratom(pts[0][i], pts[1][j], sg, v); std::vector<u32> t = v; if (WL.add(t)) { WL.rows.pop_back(); WL.piv.pop_back(); continue; }
            if (W.add(v)) { cov++; if (chosen) { chosen->push_back(0); chosen->push_back((int)i); chosen->push_back(1); chosen->push_back((int)j); chosen->push_back(0); chosen->push_back(sg); } if (cov >= m * n) break; } } }
    else if (ALLB == 2) { // composite bridges: P a colour-I point, Q = (x of II-point a, y of II-point b); and the mirror image
        for (size_t i = 0; i < pts[0].size() && cov < m * n; i++) for (size_t a = 0; a < pts[1].size() && cov < m * n; a++) for (size_t b = 0; b < pts[1].size() && cov < m * n; b++) for (int sg = 0; sg < 4; sg++) {
            Pt Q = pts[1][a]; memcpy(Q.y, pts[1][b].y, sizeof Q.y); bratom(pts[0][i], Q, sg, v); std::vector<u32> t = v; if (WL.add(t)) { WL.rows.pop_back(); WL.piv.pop_back(); continue; }
            if (W.add(v)) { cov++; if (chosen) { chosen->push_back(0); chosen->push_back((int)i); chosen->push_back((int)a); chosen->push_back((int)b); chosen->push_back(7); chosen->push_back(sg); } if (cov >= m * n) break; } }
        for (size_t j = 0; j < pts[1].size() && cov < m * n; j++) for (size_t a = 0; a < pts[0].size() && cov < m * n; a++) for (size_t b = 0; b < pts[0].size() && cov < m * n; b++) for (int sg = 0; sg < 4; sg++) { if (a == b) continue;
            Pt P = pts[0][a]; memcpy(P.y, pts[0][b].y, sizeof P.y); bratom(P, pts[1][j], sg, v); std::vector<u32> t = v; if (WL.add(t)) { WL.rows.pop_back(); WL.piv.pop_back(); continue; }
            if (W.add(v)) { cov++; if (chosen) { chosen->push_back(1); chosen->push_back((int)j); chosen->push_back((int)a); chosen->push_back((int)b); chosen->push_back(8); chosen->push_back(sg); } if (cov >= m * n) break; } } }
    else { // all ordered pairs of distinct points of any colours, both twists
        std::vector<std::pair<int, int>> all; for (int c = 0; c < 3; c++) for (size_t q = 0; q < pts[c].size(); q++) all.push_back({c, (int)q});
        for (size_t a = 0; a < all.size() && cov < m * n; a++) for (size_t b = 0; b < all.size() && cov < m * n; b++) { if (a == b) continue; for (int tw = 0; tw < 2 && cov < m * n; tw++) for (int sg = 0; sg < 4; sg++) { if (tw == 1 && b < a) continue;
                bratom2(pts[all[a].first][all[a].second], pts[all[b].first][all[b].second], sg, tw, v); std::vector<u32> t = v; if (WL.add(t)) { WL.rows.pop_back(); WL.piv.pop_back(); continue; }
                if (W.add(v)) { cov++; if (chosen) { chosen->push_back(all[a].first); chosen->push_back(all[a].second); chosen->push_back(all[b].first); chosen->push_back(all[b].second); chosen->push_back(tw); chosen->push_back(sg); } if (cov >= m * n) break; } } } }
    if (rankW) *rankW = W.rows.size(); return cov; }
static bool loadf(const char *fn) { FILE *f = fopen(fn, "r"); int e; if (!f || fscanf(f, "%d %d %d %d %d %d", &m, &n, &cnt[0], &cnt[1], &cnt[2], &e) != 6) return false; D = 4 * m * n;
    for (int c = 0; c < 3; c++) { pts[c].resize(cnt[c]); for (auto &P : pts[c]) { for (int j = 0; j < m; j++) fscanf(f, "%d", &P.x[j]); for (int k = 0; k < n; k++) fscanf(f, "%d", &P.y[k]); } }
    for (int q = 0; q < e; q++) { int a, b, c; fscanf(f, "%d %d %d", &a, &b, &c); }
    char tag[16]; while (fscanf(f, "%15s", tag) == 1) { if (tag[0] != 'F') break; std::vector<int> A(2 * m), C(2 * n); for (auto &x : A) fscanf(f, "%d", &x); for (auto &x : C) fscanf(f, "%d", &x); fixedA.push_back(A); fixedC.push_back(C); }
    fclose(f); return true; }
static int savef(const char *fn) { std::vector<int> ch; int dp; int cur = evaluate(0, &dp, &ch); int ne = ch.size() / 6;
    FILE *f = fopen(fn, "w"); fprintf(f, "%d %d %d %d %d %d\n", m, n, (int)pts[0].size(), (int)pts[1].size(), (int)pts[2].size(), ne); for (int c = 0; c < 3; c++) for (auto &P : pts[c]) { for (int j = 0; j < m; j++) fprintf(f, "%d ", P.x[j]); for (int k = 0; k < n; k++) fprintf(f, "%d ", P.y[k]); fprintf(f, "\n"); } fprintf(f, "G\n"); for (int q = 0; q < ne; q++) fprintf(f, "%d %d %d %d %d %d\n", ch[6 * q], ch[6 * q + 1], ch[6 * q + 2], ch[6 * q + 3], ch[6 * q + 4], ch[6 * q + 5]); for (size_t q = 0; q < fixedA.size(); q++) { fprintf(f, "F"); for (int x : fixedA[q]) fprintf(f, " %d", x); for (int x : fixedC[q]) fprintf(f, " %d", x); fprintf(f, "\n"); } fprintf(f, "# covered %d of %d\n", cur, m * n); fclose(f);
    return 2 * ((int)pts[0].size() + (int)pts[1].size() + (int)pts[2].size()) + ne + (int)fixedA.size(); }
static void randpt(Pt &P) { for (int j = 0; j < m; j++) P.x[j] = 0; for (int k = 0; k < n; k++) P.y[k] = 0; int wx = 1 + rnd() % 3, wy = 1 + rnd() % 3; for (int q = 0; q < wx; q++) P.x[rnd() % m] = (rnd() & 1) ? 1 : -1; for (int q = 0; q < wy; q++) P.y[rnd() % n] = (rnd() & 1) ? 1 : -1; }
static bool zerov(const int *v, int k) { for (int i = 0; i < k; i++) if (v[i]) return false; return true; }
int main(int argc, char **argv) {
    if (argc < 3) return 1; std::string mode = argv[1]; ALLB = getenv("ALLB") ? atoi(getenv("ALLB")) : 0;
    if (mode == "eval" || mode == "drop") { if (!loadf(argv[2])) return 1; int rw, dp; int c = evaluate(&rw, &dp); int P = pts[0].size() + pts[1].size() + pts[2].size();
        printf("2x%dx%d points %zu/%zu/%zu: covered %d of %d with all bridges offered; dim from points alone %d; implied rank %d\n", m, n, pts[0].size(), pts[1].size(), pts[2].size(), c, m * n, dp, c == m * n ? 2 * P + (int)fixedA.size() + m * n - dp : -1);
        if (mode == "drop") for (int col = 0; col < 3; col++) for (size_t q = 0; q < pts[col].size(); q++) { Pt save = pts[col][q]; pts[col].erase(pts[col].begin() + q); int dp2; int c2 = evaluate(0, &dp2); printf("  drop colour %d point %zu: covered %d of %d%s\n", col, q, c2, m * n, c2 == m * n ? "  <== STILL COMPLETE" : ""); if (c2 == m * n && argc > 3) { savef(argv[3]); } pts[col].insert(pts[col].begin() + q, save); }
        return 0; }
    if (mode == "prune") { // remove points greedily while the design stays complete; write the result
        if (!loadf(argv[2])) return 1; int dp; int c = evaluate(0, &dp); int P0 = pts[0].size() + pts[1].size() + pts[2].size(); if (c != m * n) { printf("2x%dx%d: input not complete (%d of %d) with %d points\n", m, n, c, m * n, P0); return 2; }
        bool ch = true; while (ch) { ch = false; for (int col = 0; col < 3 && !ch; col++) for (size_t q = 0; q < pts[col].size() && !ch; q++) { Pt save = pts[col][q]; pts[col].erase(pts[col].begin() + q); if (evaluate() == m * n) ch = true; else pts[col].insert(pts[col].begin() + q, save); } }
        for (int col = 0; col < 3; col++) cnt[col] = pts[col].size(); int r = savef(argv[3]); printf("2x%dx%d: pruned %d -> %d points, rank %d\n", m, n, P0, cnt[0] + cnt[1] + cnt[2], r); return 0; }
    if (mode == "anneal") { m = atoi(argv[2]); n = atoi(argv[3]); cnt[0] = atoi(argv[4]); cnt[1] = atoi(argv[5]); cnt[2] = atoi(argv[6]); rs = strtoull(argv[7], 0, 10) * 0x9E3779B97F4A7C15ULL + 4242; long long iters = atoll(argv[8]); double T0 = atof(argv[9]); const char *out = argv[10]; D = 4 * m * n;
        if (argc > 11) { int want[3] = {cnt[0], cnt[1], cnt[2]}; if (!loadf(argv[11])) return 1; for (int c = 0; c < 3; c++) { while ((int)pts[c].size() > want[c]) pts[c].erase(pts[c].begin() + rnd() % pts[c].size()); while ((int)pts[c].size() < want[c]) { Pt P; randpt(P); pts[c].push_back(P); } cnt[c] = want[c]; } }
        else for (int c = 0; c < 3; c++) { pts[c].resize(cnt[c]); for (auto &P : pts[c]) randpt(P); }
        int frozen[3] = {0, 0, 0}; if (getenv("FROZEN")) sscanf(getenv("FROZEN"), "%d,%d,%d", &frozen[0], &frozen[1], &frozen[2]);
        int freef = getenv("FREEF") ? atoi(getenv("FREEF")) : 0;   // free rank-two products (4 free vectors each), cost one product each
        for (int q = 0; q < freef; q++) { std::vector<int> A(2 * m, 0), C(2 * n, 0); for (int h = 0; h < 2; h++) { A[h * m + rnd() % m] = 1; C[(rnd() % n) * 2 + h] = 1; } fixedA.push_back(A); fixedC.push_back(C); }
        int cur = m * n - evaluate(), best = cur; double T = T0, tfloor = getenv("TFLOOR") ? atof(getenv("TFLOOR")) : 0.1; printf("2x%dx%d points %d/%d/%d (rank if complete: about %d); start deficit %d\n", m, n, cnt[0], cnt[1], cnt[2], m * n + cnt[0] + cnt[1] + cnt[2], cur); fflush(stdout);
        for (long long it = 0; it < iters && cur > 0; it++) { u64 z = rnd();
            if (freef && (z >> 56) % 8 == 0) { int q = (int)fixedA.size() - 1 - (int)((z >> 20) % freef); std::vector<int> oa = fixedA[q], oc = fixedC[q]; if ((z >> 40) & 1) fixedA[q][(z >> 44) % (2 * m)] = (int)((z >> 50) % 3) - 1; else fixedC[q][(z >> 44) % (2 * n)] = (int)((z >> 50) % 3) - 1;
                int nw = m * n - evaluate(); if (nw <= cur || (double)(rnd() >> 11) / 9007199254740992.0 < exp((cur - nw) / T)) { cur = nw; if (cur < best) { best = cur; printf("iter %lld deficit %d (free product move)\n", it, cur); fflush(stdout); } } else { fixedA[q] = oa; fixedC[q] = oc; } continue; }
            int c = (z >> 16) % 3; if (cnt[c] <= frozen[c]) continue; int q = frozen[c] + (z >> 24) % (cnt[c] - frozen[c]); Pt old = pts[c][q]; int kind = (z >> 8) % 10; Pt &P = pts[c][q];
            if (kind >= 5 && kind < 8 && cnt[0] && cnt[1] && cnt[2]) { // triangle completion: make point q of colour c the signed sum/difference of two points of the other colours
                int c1 = (c + 1) % 3, c2 = (c + 2) % 3; const Pt &A1 = pts[c1][rnd() % cnt[c1]], &A2 = pts[c2][rnd() % cnt[c2]]; int s1 = (rnd() & 1) ? 1 : -1, s2 = (rnd() & 1) ? 1 : -1; bool okv = true;
                for (int j = 0; j < m; j++) { int t = A1.x[j] + s1 * A2.x[j]; if (t > 1 || t < -1) okv = false; P.x[j] = t; } for (int k = 0; k < n; k++) { int t = A1.y[k] + s2 * A2.y[k]; if (t > 1 || t < -1) okv = false; P.y[k] = t; }
                if (!okv || zerov(P.x, m) || zerov(P.y, n)) { P = old; continue; } }
            else if (kind < 8) { if ((z >> 40) & 1) { P.x[(z >> 44) % m] = (int)((z >> 50) % 3) - 1; if (zerov(P.x, m)) { P = old; continue; } } else { P.y[(z >> 44) % n] = (int)((z >> 50) % 3) - 1; if (zerov(P.y, n)) { P = old; continue; } } } else randpt(P);
            int nw = m * n - evaluate();
            if (nw <= cur || (double)(rnd() >> 11) / 9007199254740992.0 < exp((cur - nw) / T)) { cur = nw; if (cur < best) { best = cur; printf("iter %lld deficit %d\n", it, cur); fflush(stdout); } } else P = old;
            T = std::max(tfloor, T * 0.9999); }
        if (cur == 0) { int r = savef(out); int dp; evaluate(0, &dp); printf("*** COMPLETE DESIGN: points %d, rank %d, written to %s\n", cnt[0] + cnt[1] + cnt[2], r, out); return 0; }
        printf("end: best deficit %d\n", best); return 2; }
    return 1; }
