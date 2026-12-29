// check2.cpp — checker no. 2 (independent of fmm.py's tensor accumulation).
// Runs the scheme AS AN ALGORITHM: for inputs A (n x m), B (m x p) it forms the r products
// (sum U_t[i,j] A[i,j]) * (sum V_t[j,k] B[j,k]) and reconstructs C[i,k] = sum_t W_t[k,i] * product_t,
// then compares with the ordinary product A*B.  Exact rational arithmetic (__int128 numerator/denominator).
// Test 1 (complete, equivalent to a symbolic check because the map is bilinear): all pairs of basis matrices.
// Test 2: random integer matrices with entries in [-99, 99].
// Input: "n m p r" then r lines, each with n*m + m*p + p*n tokens "a" or "a/b". Option: --mod2 (arithmetic mod 2).
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <vector>
#include <string>
typedef __int128 I;
static I gcd_(I a, I b) { if (a < 0) a = -a; if (b < 0) b = -b; while (b) { I t = a % b; a = b; b = t; } return a; }
struct Q { I n, d; Q(I a = 0, I b = 1) { if (b < 0) { a = -a; b = -b; } I g = gcd_(a, b); if (g == 0) g = 1; n = a / g; d = b / g; } };
static Q operator+(Q a, Q b) { return Q(a.n * b.d + b.n * a.d, a.d * b.d); }
static Q operator*(Q a, Q b) { return Q(a.n * b.n, a.d * b.d); }
static bool eq(Q a, Q b) { return a.n == b.n && a.d == b.d; }
static bool mod2 = false;
static Q red(Q a) { if (!mod2) return a; if (a.d % 2 == 0) { fprintf(stderr, "even denominator in mod-2 mode\n"); exit(2); } return Q(((a.n % 2) + 2) % 2, 1); }
int main(int argc, char **argv) {
    if (argc < 2) return 1; if (argc > 2 && !strcmp(argv[2], "--mod2")) mod2 = true;
    FILE *f = fopen(argv[1], "r"); int n, m, p, r; if (!f || fscanf(f, "%d %d %d %d", &n, &m, &p, &r) != 4) { printf("cannot read\n"); return 1; }
    int na = n * m, nb = m * p, nc = p * n; std::vector<Q> U(r * na), V(r * nb), W(r * nc); bool integral = true; long long maxabs = 0;
    auto rd = [&](Q &q) { char buf[128]; if (fscanf(f, "%127s", buf) != 1) { printf("short file\n"); exit(1); } char *s = strchr(buf, '/'); long long a = atoll(buf), b = 1; if (s) b = atoll(s + 1); q = Q(a, b); if (q.d != 1) integral = false; long long v = (long long)(q.n < 0 ? -q.n : q.n); if (v > maxabs) maxabs = v; };
    for (int t = 0; t < r; t++) { for (int i = 0; i < na; i++) rd(U[t * na + i]); for (int i = 0; i < nb; i++) rd(V[t * nb + i]); for (int i = 0; i < nc; i++) rd(W[t * nc + i]); }
    auto run = [&](const std::vector<Q> &A, const std::vector<Q> &B) { // returns true if algorithm output == A*B
        std::vector<Q> C(n * p);
        for (int t = 0; t < r; t++) { Q l, rr; for (int i = 0; i < na; i++) if (U[t * na + i].n != 0 && A[i].n != 0) l = l + U[t * na + i] * A[i];
            for (int i = 0; i < nb; i++) if (V[t * nb + i].n != 0 && B[i].n != 0) rr = rr + V[t * nb + i] * B[i];
            Q pr = l * rr; if (pr.n == 0) continue;
            for (int k = 0; k < p; k++) for (int i = 0; i < n; i++) { Q w = W[t * nc + k * n + i]; if (w.n != 0) C[i * p + k] = C[i * p + k] + w * pr; } }
        for (int i = 0; i < n; i++) for (int k = 0; k < p; k++) { Q s; for (int j = 0; j < m; j++) s = s + A[i * m + j] * B[j * p + k]; if (!eq(red(C[i * p + k]), red(s))) return false; }
        return true; };
    long bad = 0, tot = 0;
    for (int x = 0; x < na; x++) for (int y = 0; y < nb; y++) { std::vector<Q> A(na), B(nb); A[x] = Q(1); B[y] = Q(1); tot++; if (!run(A, B)) bad++; }
    unsigned long long s = 88172645463325252ULL; long rbad = 0; int R = 200;
    for (int it = 0; it < R; it++) { std::vector<Q> A(na), B(nb); for (auto &q : A) { s ^= s << 13; s ^= s >> 7; s ^= s << 17; q = Q((long long)(s % 199) - 99); } for (auto &q : B) { s ^= s << 13; s ^= s >> 7; s ^= s << 17; q = Q((long long)(s % 199) - 99); } if (!run(A, B)) rbad++; }
    printf("checker2: %dx%dx%d rank %d ring %s%s max|numerator| %lld : basis pairs failed %ld of %ld ; random integer tests failed %ld of %d => %s\n", n, m, p, r,
           mod2 ? "GF(2)" : (integral ? "Z" : "Q"), "", maxabs, bad, tot, rbad, R, (bad == 0 && rbad == 0) ? "VALID" : "INVALID");
    return (bad == 0 && rbad == 0) ? 0 : 3;
}
