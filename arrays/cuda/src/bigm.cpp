// Exhaustive check: can an m >= 2^64 lie in M(t) for three or more t in (t1, L] (which every m of
// an output line must)? m in M(t) iff m = s^2 - t1^2 with t^2 = t1^2 + u (2s + u) for a divisor
// u < t - t1 (then u and D/u = 2s + u have the same parity automatically). s is fixed by m and t1.
// m >= 2^64 needs s >= 2^32, and u (2s + u) <= L^2 then forces u <= UMAX = floor(L^2 / 2^33).
// For each t1 and each u, every t gives one s; the other u' in (u, UMAX] are tested for a square
// t'^2 = t1^2 + u'(2s + u') <= L^2. Each (t1, s) is counted once, from its smallest u.
// build: g++ -O3 -march=native -pthread -o bigm bigm.cpp      run: ./bigm L threads
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <mutex>
#include <thread>
#include <vector>

typedef unsigned long long u64;
typedef unsigned __int128 u128;

static u64 isqrt(u64 x)
{
    u64 r = (u64)std::sqrt((long double)x);
    while (r * r > x) --r;
    while ((r + 1) * (r + 1) <= x) ++r;
    return r;
}

int main(int argc, char** argv)
{
    const u64 L = strtoull(argv[1], 0, 10);
    const int nth = argc > 2 ? atoi(argv[2]) : 16;
    const u64 L2 = L * L;
    const u64 UMAX = L2 >> 33;
    const u128 TWO64 = (u128)1 << 64;
    std::mutex mtx;
    u64 total_big = 0, shared2 = 0, shared3 = 0;
    std::vector<std::thread> th;
    for (int i = 0; i < nth; ++i)
        th.emplace_back([&, i] {
            u64 big = 0, s2 = 0, s3 = 0;
            for (u64 t1 = i; t1 + 3 <= L; t1 += nth)
                for (u64 u = 1; u <= UMAX; ++u) {
                    // smallest t with u(2s+u) >= u(2^33 + u), i.e. s >= 2^32
                    u64 tmin = isqrt(t1 * t1 + u * ((1ULL << 33) + u));
                    for (u64 t = tmin; t <= L; ++t) {
                        if (t <= t1) continue;
                        u64 D = t * t - t1 * t1;
                        if (D < u * u || (D - u * u) % (2 * u)) continue;
                        u64 s = (D - u * u) / (2 * u);
                        if (u >= t - t1) continue;
                        if ((u128)s * s - (u128)t1 * t1 < TWO64) continue;
                        ++big;
                        int k = 1;
                        for (u64 v = u + 1; v <= UMAX; ++v) {
                            u128 x = (u128)t1 * t1 + (u128)v * (2 * s + v);
                            if (x > L2) break;
                            u64 r = isqrt((u64)x);
                            if (r * r == (u64)x && v < r - t1) ++k;
                        }
                        if (k >= 2) ++s2;
                        if (k >= 3) {
                            ++s3;
                            std::lock_guard<std::mutex> lk(mtx);
                            printf("t1=%llu s=%llu shared by %d t's\n", t1, s, k);
                        }
                    }
                }
            std::lock_guard<std::mutex> lk(mtx);
            total_big += big; shared2 += s2; shared3 += s3;
        });
    for (auto& x : th) x.join();
    printf("L=%llu UMAX=%llu: (t1, m) with m >= 2^64 in some M(t): %llu; in >= 2 of the M(t): %llu; in >= 3: %llu\n",
           L, UMAX, total_big, shared2, shared3);
}
