// Search for "square arrays": positive integers m_1..m_s and integers 0 <= t_1 < ... < t_4 <= L
// with m_j + t_l^2 a perfect square for every j, l.
// Normalised form of A + B ⊆ squares with A = {0, m_1..m_s}, B = {t_1^2..t_4^2}:
//   s = 3 : 4x4  (known, Guy / Lagrange / Choudhry)
//   s = 4 : 5x4  (asked for by Choudhry 2025, arXiv:2508.07806; found by Levinstein 2026)
//   s = 5 : 6x4  (gives a 4-sample leaf-corona energy collision)
// Each 4-set T is found exactly once, from its two smallest elements (t1, t2).
//
// build: clang++ -O3 -std=c++20 -march=native -o sqarray sqarray.cpp
// run:   ./sqarray L threads minM

#include <cstdio>
#include <cstdlib>
#include <cstdint>
#include <cmath>
#include <vector>
#include <thread>
#include <mutex>
#include <atomic>
#include <algorithm>
#include <unordered_map>
#include <map>

typedef unsigned long long u64;
typedef unsigned __int128 u128;

static std::vector<uint32_t> spf;      // smallest prime factor up to SPFN
static std::vector<uint32_t> primes;   // primes up to PMAX for trial division
static u64 SPFN;

static void sieve(u64 n) {
    spf.assign(n + 1, 0);
    for (u64 i = 2; i <= n; ++i)
        if (!spf[i]) { for (u64 j = i; j <= n; j += i) if (!spf[j]) spf[j] = (uint32_t)i; }
}

// factor x into (p, e) list, accumulating into f
static void factor_into(u64 x, std::map<u64, int>& f) {
    if (x <= SPFN) {
        while (x > 1) { u64 p = spf[x]; while (x % p == 0) { x /= p; f[p]++; } }
        return;
    }
    for (uint32_t p : primes) {
        if ((u64)p * p > x) break;
        if (x % p == 0) { do { x /= p; f[p]++; } while (x % p == 0); }
    }
    if (x > 1) f[x]++;
}

static void divisors_of(const std::map<u64, int>& f, std::vector<u64>& out) {
    out.assign(1, 1);
    for (auto& [p, e] : f) {
        size_t sz = out.size();
        u64 pk = 1;
        for (int k = 1; k <= e; ++k) {
            pk *= p;
            for (size_t i = 0; i < sz; ++i) out.push_back(out[i] * pk);
        }
    }
}

static inline bool is_square(u128 x, u64* root = nullptr) {
    long double r = sqrtl((long double)x);
    u64 s = (u64)r;
    while ((u128)s * s > x) --s;
    while ((u128)(s + 1) * (s + 1) <= x) ++s;
    if (root) *root = s;
    return (u128)s * s == x;
}

static std::mutex out_mtx;
static std::atomic<u64> n44{0}, n54{0}, n64{0};

static void work(u64 L, int tid, int nth, int minM) {
    std::vector<u64> divs, M12, divm;
    std::map<u64, int> f;
    for (u64 t2 = 1 + tid; t2 <= L; t2 += nth) {
        for (u64 t1 = 0; t1 < t2; ++t1) {
            // D = (t2 - t1)(t2 + t1); pairs D = u*v, u < v, same parity -> y1 = (v-u)/2, m = y1^2 - t1^2
            f.clear();
            factor_into(t2 - t1, f);
            factor_into(t2 + t1, f);
            divisors_of(f, divs);
            u64 D = (t2 - t1) * (t2 + t1);
            M12.clear();
            for (u64 u : divs) {
                if ((u128)u * u >= D) continue;
                u64 v = D / u;
                if ((u ^ v) & 1) continue;
                u64 y1 = (v - u) / 2;
                if (y1 <= t1) continue;
                M12.push_back((y1 - t1) * (y1 + t1));   // m > 0
            }
            if ((int)M12.size() < minM) continue;
            std::sort(M12.begin(), M12.end());
            M12.erase(std::unique(M12.begin(), M12.end()), M12.end());
            if ((int)M12.size() < minM) continue;
            size_t S = M12.size();
            size_t W = (S + 63) / 64;
            // for each m, list t in (t2, L] with m + t^2 square; record bitset per t
            std::unordered_map<u64, std::vector<u64>> tb;
            for (size_t j = 0; j < S; ++j) {
                u64 m = M12[j];
                // m = (y1 - t1)(y1 + t1) is known from construction; refactor directly
                u64 y1;
                is_square((u128)m + (u128)t1 * t1, &y1);
                f.clear();
                factor_into(y1 - t1, f);
                factor_into(y1 + t1, f);
                divisors_of(f, divm);
                for (u64 d : divm) {
                    if ((u128)d * d >= m) continue;
                    u64 e = m / d;
                    if ((d ^ e) & 1) continue;
                    u64 t = (e - d) / 2;
                    if (t <= t2 || t > L) continue;
                    auto& bs = tb[t];
                    if (bs.empty()) bs.assign(W, 0);
                    bs[j >> 6] |= 1ULL << (j & 63);
                }
            }
            // candidate t3 with >= minM hits
            std::vector<std::pair<u64, const std::vector<u64>*>> cand;
            for (auto& [t, bs] : tb) {
                int c = 0; for (u64 w : bs) c += __builtin_popcountll(w);
                if (c >= minM) cand.push_back({t, &bs});
            }
            if (cand.size() < 2) continue;
            std::sort(cand.begin(), cand.end());
            for (size_t a = 0; a < cand.size(); ++a)
                for (size_t b = a + 1; b < cand.size(); ++b) {
                    int c = 0;
                    for (size_t w = 0; w < W; ++w) c += __builtin_popcountll((*cand[a].second)[w] & (*cand[b].second)[w]);
                    if (c < minM) continue;
                    if (c >= 3) n44++;
                    if (c >= 4) n54++;
                    if (c >= 5) n64++;
                    std::lock_guard<std::mutex> lk(out_mtx);
                    printf("%d T= %llu %llu %llu %llu  M=", c, t1, t2, cand[a].first, cand[b].first);
                    for (size_t w = 0; w < W; ++w) {
                        u64 x = (*cand[a].second)[w] & (*cand[b].second)[w];
                        while (x) { int i = __builtin_ctzll(x); x &= x - 1; printf(" %llu", M12[w * 64 + i]); }
                    }
                    printf("\n");
                    fflush(stdout);
                }
        }
    }
}

int main(int argc, char** argv) {
    u64 L = argc > 1 ? strtoull(argv[1], 0, 10) : 2000;
    int nth = argc > 2 ? atoi(argv[2]) : 8;
    int minM = argc > 3 ? atoi(argv[3]) : 3;
    SPFN = 2 * L + 2;
    sieve(SPFN);
    // trial-division primes up to sqrt(max piece) ~ 2L^2 -> primes up to ~ 2L
    u64 PMAX = (u64)std::sqrt((long double)(4.0L * L * L)) + 10;
    std::vector<char> isc(PMAX + 1, 0);
    for (u64 i = 2; i <= PMAX; ++i) if (!isc[i]) { primes.push_back((uint32_t)i); for (u64 j = i * i; j <= PMAX; j += i) isc[j] = 1; }
    std::vector<std::thread> th;
    for (int i = 0; i < nth; ++i) th.emplace_back(work, L, i, nth, minM);
    for (auto& x : th) x.join();
    fprintf(stderr, "L=%llu  4x4(T-sets with >=3 m)=%llu  5x4(>=4)=%llu  6x4(>=5)=%llu\n",
            L, (u64)n44, (u64)n54, (u64)n64);
}
