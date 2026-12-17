// Rational-point search on C_S = { x in Q : x + c is a rational square for every c in S }.
// A rational x = X / lam^2 corresponds to an integer X with X + lam^2 c a square for all c.
// Using the first two elements: (y2 - y1)(y2 + y1) = lam^2 (c2 - c1), enumerate divisor pairs.
// Used to extend a square-sumset array A + B ⊆ squares by one element on either side.
//
// build: clang++ -O3 -std=c++20 -march=native -o extend extend.cpp
// run:   ./extend LAMMAX threads c1 c2 c3 ...   (prints new primitive points x = X/lam^2)

#include <cstdio>
#include <cstdlib>
#include <cstdint>
#include <cmath>
#include <vector>
#include <map>
#include <set>
#include <thread>
#include <mutex>
#include <algorithm>
#include <numeric>

typedef long long i64;
typedef unsigned long long u64;
typedef __int128 i128;
typedef unsigned __int128 u128;

static std::vector<uint32_t> spf;

static void factor_small(u64 x, std::map<u64, int>& f) {
    while (x > 1) { u64 p = spf[x]; while (x % p == 0) { x /= p; f[p]++; } }
}
static void factor_trial(u64 x, std::map<u64, int>& f) {
    for (u64 p = 2; p * p <= x; p += (p == 2 ? 1 : 2))
        while (x % p == 0) { x /= p; f[p]++; }
    if (x > 1) f[x]++;
}
static bool isqr(i128 x, u128* r = nullptr) {
    if (x < 0) return false;
    u128 ux = (u128)x;
    long double s = sqrtl((long double)ux);
    u128 q = (u128)s;
    while (q * q > ux) --q;
    while ((q + 1) * (q + 1) <= ux) ++q;
    if (r) *r = q;
    return q * q == ux;
}
static void print128(i128 v) {
    if (v < 0) { putchar('-'); v = -v; }
    char buf[64]; int n = 0; u128 u = (u128)v;
    if (u == 0) buf[n++] = '0';
    while (u) { buf[n++] = '0' + (int)(u % 10); u /= 10; }
    while (n) putchar(buf[--n]);
}

static std::mutex mtx;

int main(int argc, char** argv) {
    if (argc < 5) { fprintf(stderr, "usage: extend LAMMAX threads c1 c2 [c3 ...]\n"); return 1; }
    u64 LAM = strtoull(argv[1], 0, 10);
    int nth = atoi(argv[2]);
    std::vector<i64> c;
    for (int i = 3; i < argc; ++i) c.push_back(strtoll(argv[i], 0, 10));
    std::sort(c.begin(), c.end());
    // choose the pair with the smallest positive difference as the factorised pair
    size_t pa = 0, pb = 1;
    for (size_t i = 0; i + 1 < c.size(); ++i) if (c[i + 1] - c[i] < c[pb] - c[pa]) { pa = i; pb = i + 1; }
    i64 c1 = c[pa], c2 = c[pb];
    u64 diff = (u64)(c2 - c1);
    std::map<u64, int> fd; factor_trial(diff, fd);
    spf.assign(LAM + 1, 0);
    for (u64 i = 2; i <= LAM; ++i) if (!spf[i]) for (u64 j = i; j <= LAM; j += i) if (!spf[j]) spf[j] = (uint32_t)i;

    std::vector<std::thread> th;
    for (int tid = 0; tid < nth; ++tid) th.emplace_back([&, tid]() {
        std::vector<u128> divs;
        for (u64 lam = 1 + tid; lam <= LAM; lam += nth) {
            std::map<u64, int> f = fd;
            std::map<u64, int> fl; if (lam > 1) factor_small(lam, fl);
            for (auto& [p, e] : fl) f[p] += 2 * e;
            u128 N = (u128)lam * lam * diff;
            divs.assign(1, 1);
            for (auto& [p, e] : f) {
                size_t sz = divs.size(); u128 pk = 1;
                for (int k = 1; k <= e; ++k) { pk *= p; for (size_t i = 0; i < sz; ++i) divs.push_back(divs[i] * pk); }
            }
            i128 L2 = (i128)lam * lam;
            for (u128 u : divs) {
                if (u * u >= N) continue;
                u128 v = N / u;
                if ((u ^ v) & 1) continue;
                u128 y1 = (v - u) / 2;                 // X + lam^2 c1 = y1^2
                i128 X = (i128)(y1 * y1) - L2 * c1;
                bool ok = true;
                for (size_t i = 0; i < c.size() && ok; ++i) {
                    if (i == pa || i == pb) continue;
                    ok = isqr(X + L2 * c[i]);
                }
                if (!ok) continue;
                // primitive in lam: skip if X/lam^2 is representable with a smaller lam (some p^2 | lam^2 divides X)
                bool prim = true;
                for (auto& [p, e] : fl) { i128 pp = (i128)p * p; if (X % pp == 0) { prim = false; break; } }
                if (!prim) continue;
                std::lock_guard<std::mutex> lk(mtx);
                printf("lam=%llu X=", lam); print128(X); printf("  (x = X/lam^2)\n"); fflush(stdout);
            }
        }
    });
    for (auto& t : th) t.join();
}
