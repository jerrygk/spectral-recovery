// GPU search for square arrays: positive m_1..m_s and 0 <= t1 < t2 < t3 < t4 <= L with every
// m_j + t_l^2 a perfect square. Same problem, quadruples and output lines as sqarray.cpp
// (each 4-set T found once, from its smallest elements); integer arithmetic only, m in 128 bits.
//
// Method. For fixed t1 let M(t) = { m > 0 : m + t1^2 and m + t^2 are squares } for t > t1. The m's
// of a quadruple are exactly M(t2) & M(t3) & M(t4); sqarray prints those with >= minM of them.
// With a = t - t1, b = t + t1, D = ab, the m's in M(t) are the divisors u < a of D with u, D/u of
// equal parity (y1 = (D/u - u)/2 > t1 <=> u < a): with g = 1 (a odd) or 2 (a even), A = a/g,
// B = b/g, N = AB, they are u = g w for the divisors w < A of N, y1 = g (N/w - w)/2, m = y1^2 - t1^2.
// Only pairs (t1, t) with |M(t)| >= minM, and only m's lying in >= 3 of the M(t), can take part,
// and each of (t2,t3), (t2,t4), (t3,t4) must share >= minM m's.
//   GPU, per chunk of t1 rows: (1) one entry (t1, m, t) per m of every pair with |M(t)| >= minM;
//   (2) radix-sort entries by (t1, m), two stable 64-bit passes; (3) for each run of one (t1, m)
//   with >= 3 entries, one key (t1, ta, tb) per pair ta < tb of its t's; (4) radix-sort those keys
//   and keep each (t1, ta, tb) reached by >= minM m's.
//   CPU: per t1, every t2 < t3 < t4 whose three pairs all survived is a proposal; each proposal is
//   recomputed exactly from scratch (128-bit) and printed only if it has >= minM m's.
// --cpu N runs this method on the CPU only (std::sort, hash maps); --cpu-pairs N runs sqarray's
// own per-pair method in 128 bits (the reference beyond sqarray's u64 range).
//
// build (WSL): nvcc -O3 -std=c++17 -arch=sm_86 -Xcompiler -O3,-march=native,-pthread
//              -o sqarray_gpu sqarray_gpu.cu
// run:   ./sqarray_gpu L minM [--start T1] [--ckpt FILE] [--cpu N | --cpu-pairs N]
//   lines go to stdout as found (unsorted, like sqarray); progress and summary to stderr.

#include <cub/cub.cuh>
#include <cuda_runtime.h>

#include <algorithm>
#include <atomic>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <map>
#include <mutex>
#include <string>
#include <thread>
#include <unordered_map>
#include <unordered_set>
#include <vector>

typedef unsigned long long u64;
typedef unsigned __int128 u128;

#define CHECK(call)                                                                              \
    do {                                                                                         \
        cudaError_t s_ = (call);                                                                 \
        if (s_ != cudaSuccess) {                                                                 \
            fprintf(stderr, "CUDA error %s at %s:%d\n", cudaGetErrorString(s_), __FILE__, __LINE__); \
            exit(3);                                                                             \
        }                                                                                        \
    } while (0)

constexpr int NP = 40;    // distinct primes per factorisation
constexpr int WMAX = 64;  // w's kept per thread; more are regenerated
constexpr int TB = 21;    // bits per t in packed keys (L < 2^21)
constexpr u64 TMASK = (1ULL << TB) - 1;

// ------------------------------------------------------------------ shared helpers

struct Fact {
    uint32_t p[NP];
    int e[NP];
    int n;
};

__host__ __device__ inline bool fact_add(Fact& f, uint32_t x, int mult, const uint32_t* spf)
{
    while (x > 1) {
        uint32_t p = spf[x];
        int c = 0;
        do { x /= p; ++c; } while (x % p == 0);
        int k = 0;
        while (k < f.n && f.p[k] != p) ++k;
        if (k == f.n) {
            if (f.n == NP) return false;
            f.p[k] = p; f.e[k] = 0; ++f.n;
        }
        f.e[k] += c * mult;
    }
    return true;
}

// visit every divisor d <= bound of prod p^e (bound >= 1); odometer with pruning
template <class V>
__host__ __device__ inline void for_divisors_le(const Fact& f, u64 bound, V&& visit)
{
    u64 base[NP + 1];
    int ex[NP];
    for (int k = 0; k <= f.n; ++k) base[k] = 1;
    for (int k = 0; k < f.n; ++k) ex[k] = 0;
    visit((u64)1);
    int i = 0;
    while (i < f.n) {
        u64 nv = base[i] * f.p[i];
        if (ex[i] < f.e[i] && nv <= bound) {
            ++ex[i];
            base[i] = nv;
            for (int k = i - 1; k >= 0; --k) base[k] = nv;
            visit(nv);
            i = 0;
        } else {
            ex[i] = 0;
            base[i] = base[i + 1];
            ++i;
        }
    }
}

static inline u64 isqrt128_host(u128 x)
{
    long double r = sqrtl((long double)x);
    u64 s = (u64)r;
    while ((u128)s * s > x) --s;
    while ((u128)(s + 1) * (s + 1) <= x) ++s;
    return s;
}

// -------------------------------------------------------------------------- GPU kernels

// (1) one block row per t1 = c0 + blockIdx.y; t runs over t1+1 .. L in tiles of blockDim.x
__global__ void __launch_bounds__(256) gen_kernel(uint32_t c0, uint32_t L, int minM,
                                                  const uint32_t* __restrict__ spf, u64* klo, u64* khi,
                                                  uint32_t* tv, unsigned long long* cnt, u64 cap)
{
    __shared__ unsigned s_off;
    __shared__ unsigned long long s_base;
    const uint32_t r = blockIdx.y, t1 = c0 + r;
    for (uint32_t tile = blockIdx.x;; tile += gridDim.x) {
        const u64 tb = (u64)t1 + 1 + (u64)tile * blockDim.x;
        if (tb > L) break;  // uniform across the block
        const uint32_t t = (uint32_t)(tb + threadIdx.x);
        int S = 0;
        Fact f;
        u64 W[WMAX];
        uint32_t g = 1, A = 0, B = 0;
        if (t <= L) {
            uint32_t a = t - t1, b = t + t1;
            g = (a & 1) ? 1 : 2;
            A = a / g;
            B = b / g;
            if (A >= 2) {
                f.n = 0;
                fact_add(f, A, 1, spf);
                fact_add(f, B, 1, spf);
                for_divisors_le(f, (u64)(A - 1), [&](u64 w) {
                    if (S < WMAX) W[S] = w;
                    ++S;
                });
            }
        }
        const int keep = (S >= minM) ? S : 0;
        if (threadIdx.x == 0) s_off = 0;
        __syncthreads();
        const unsigned my = keep ? atomicAdd(&s_off, (unsigned)keep) : 0u;
        __syncthreads();
        if (threadIdx.x == 0) s_base = s_off ? atomicAdd(cnt, (unsigned long long)s_off) : 0ULL;
        __syncthreads();
        if (keep) {
            const u64 N = (u64)A * B;
            u64 i = s_base + my;
            auto put = [&](u64 w) {
                if (i < cap) {
                    u64 y1 = g * (N / w - w) / 2;
                    u128 m = (u128)(y1 - t1) * (y1 + t1);
                    klo[i] = (u64)m;
                    khi[i] = ((u64)r << 8) | (u64)(m >> 64);
                    tv[i] = t;
                }
                ++i;
            };
            if (S <= WMAX) {
                for (int j = 0; j < S; ++j) put(W[j]);
            } else {
                for_divisors_le(f, (u64)(A - 1), put);
            }
        }
        __syncthreads();
    }
}

__global__ void iota_kernel(uint32_t* x, u64 n)
{
    for (u64 i = blockIdx.x * (u64)blockDim.x + threadIdx.x; i < n; i += (u64)gridDim.x * blockDim.x) x[i] = (uint32_t)i;
}

__global__ void gather_kernel(const u64* src, const uint32_t* idx, u64* dst, u64 n)
{
    for (u64 i = blockIdx.x * (u64)blockDim.x + threadIdx.x; i < n; i += (u64)gridDim.x * blockDim.x) dst[i] = src[idx[i]];
}

// (3) entries in sorted order idx[]; for each run of one (t1, m) with >= 3 entries, one key per t-pair
__global__ void pairs_kernel(u64 n, const uint32_t* __restrict__ idx, const u64* __restrict__ klo,
                             const u64* __restrict__ khi, const uint32_t* __restrict__ tv, u64* pk,
                             unsigned long long* pn, u64 pcap)
{
    for (u64 i = blockIdx.x * (u64)blockDim.x + threadIdx.x; i < n; i += (u64)gridDim.x * blockDim.x) {
        const uint32_t p = idx[i];
        const u64 lo = klo[p], hi = khi[p];
        if (i > 0) {
            const uint32_t q = idx[i - 1];
            if (klo[q] == lo && khi[q] == hi) continue;  // not the start of a run
        }
        u64 j = i + 1;
        while (j < n && klo[idx[j]] == lo && khi[idx[j]] == hi) ++j;
        const u64 k = j - i;
        if (k < 3) continue;
        const u64 o = atomicAdd(pn, (unsigned long long)(k * (k - 1) / 2));
        if (o + k * (k - 1) / 2 > pcap) continue;
        const u64 row = (hi >> 8) << (2 * TB);
        u64 w = o;
        for (u64 x = i; x < j; ++x) {
            const u64 tx = tv[idx[x]];
            for (u64 y = x + 1; y < j; ++y) {
                const u64 ty = tv[idx[y]];
                pk[w++] = row | (tx < ty ? (tx << TB) | ty : (ty << TB) | tx);
            }
        }
    }
}

// (4) sorted pair keys; write each key occurring >= minM times
__global__ void cand_kernel(u64 n, const u64* __restrict__ pk, int minM, u64* cand, unsigned long long* cn, u64 ccap)
{
    for (u64 i = blockIdx.x * (u64)blockDim.x + threadIdx.x; i < n; i += (u64)gridDim.x * blockDim.x) {
        const u64 key = pk[i];
        if (i > 0 && pk[i - 1] == key) continue;
        u64 j = i + 1;
        while (j < n && pk[j] == key && j - i < (u64)minM) ++j;
        if (j - i < (u64)minM) continue;
        const u64 o = atomicAdd(cn, 1ULL);
        if (o < ccap) cand[o] = key;
    }
}

// -------------------------------------------------------------------------- host side

static std::vector<uint32_t> spf;
static u64 Lg;
static int minMg;
static u64 T1END;  // exclusive bound on t1

static void sieve(u64 n)
{
    spf.assign(n + 1, 0);
    for (u64 i = 2; i <= n; ++i)
        if (!spf[i])
            for (u64 j = i; j <= n; j += i)
                if (!spf[j]) spf[j] = (uint32_t)i;
}

static std::string u128s(u128 x)
{
    if (!x) return "0";
    char buf[48];
    int i = 47;
    buf[i] = 0;
    while (x) { buf[--i] = (char)('0' + (int)(x % 10)); x /= 10; }
    return std::string(buf + i);
}

static bool is_sq(u128 x)
{
    u64 r = isqrt128_host(x);
    return (u128)r * r == x;
}

// M(t2) for t1 < t2: the m's, ascending, with their w
static void m_list(u64 t1, u64 t2, std::vector<std::pair<u128, u64>>& mw)
{
    mw.clear();
    u64 a = t2 - t1, b = t2 + t1;
    u64 g = (a & 1) ? 1 : 2;
    u64 A = a / g, B = b / g, N = A * B;
    if (A < 2) return;
    Fact f;
    f.n = 0;
    fact_add(f, (uint32_t)A, 1, spf.data());
    fact_add(f, (uint32_t)B, 1, spf.data());
    for_divisors_le(f, A - 1, [&](u64 w) {
        u64 y1 = g * (N / w - w) / 2;
        mw.push_back({(u128)(y1 - t1) * (y1 + t1), w});
    });
    std::sort(mw.begin(), mw.end());
}

static std::string format_line(int c, u64 t1, u64 t2, u64 t3, u64 t4, const std::vector<u128>& ms)
{
    std::string s = std::to_string(c) + " T= " + std::to_string(t1) + " " + std::to_string(t2) + " " +
                    std::to_string(t3) + " " + std::to_string(t4) + "  M=";
    for (u128 m : ms) s += " " + u128s(m);
    return s;
}

// exact recomputation of a proposed quadruple, independent of how it was found
static bool verify_quad(u64 t1, u64 t2, u64 t3, u64 t4, std::string& line)
{
    std::vector<std::pair<u128, u64>> mw;
    m_list(t1, t2, mw);
    std::vector<u128> common;
    for (auto& [m, w] : mw)
        if (is_sq(m + (u128)t3 * t3) && is_sq(m + (u128)t4 * t4)) common.push_back(m);
    if ((int)common.size() < minMg) return false;
    line = format_line((int)common.size(), t1, t2, t3, t4, common);
    return true;
}

static std::atomic<u64> cnt3{0}, cnt4{0}, cnt5{0}, cnt6{0}, nlines{0}, nprop{0}, nconf{0};
static std::atomic<u64> c_ent{0}, c_big{0}, c_pk{0}, c_cand{0};  // CPU sort-method intermediate counts
static std::mutex out_mtx;

static void emit(const std::vector<std::string>& lines)
{
    if (lines.empty()) return;
    std::lock_guard<std::mutex> lk(out_mtx);
    for (auto& s : lines) {
        int c = atoi(s.c_str());
        if (c >= 3) ++cnt3;
        if (c >= 4) ++cnt4;
        if (c >= 5) ++cnt5;
        if (c >= 6) ++cnt6;
        ++nlines;
        fputs(s.c_str(), stdout);
        fputc('\n', stdout);
    }
    fflush(stdout);
}

// candidate pairs (ta < tb, each shared by >= minM m's) of one t1 -> proposals by triangle closure
static void close_triangles(u64 t1, std::vector<std::pair<uint32_t, uint32_t>>& cp, std::vector<std::string>& lines)
{
    std::sort(cp.begin(), cp.end());
    std::unordered_set<u64> has;
    has.reserve(cp.size() * 2);
    for (auto& [a, b] : cp) has.insert(((u64)a << TB) | b);
    for (size_t s = 0; s < cp.size();) {
        size_t e = s;
        while (e < cp.size() && cp[e].first == cp[s].first) ++e;
        for (size_t x = s; x < e; ++x)
            for (size_t y = x + 1; y < e; ++y)
                if (has.count(((u64)cp[x].second << TB) | cp[y].second)) {
                    ++nprop;
                    std::string line;
                    if (verify_quad(t1, cp[s].first, cp[x].second, cp[y].second, line)) { ++nconf; lines.push_back(line); }
                }
        s = e;
    }
}

// sqarray's per-pair method, 128-bit (reference): factor y1 -+ t1 by trial division
static void cpu_pair(u64 t1, u64 t2, std::vector<std::string>& lines)
{
    const u64 L = Lg;
    std::vector<std::pair<u128, u64>> mw;
    m_list(t1, t2, mw);
    size_t S = mw.size();
    if ((int)S < minMg) return;
    size_t Wd = (S + 63) / 64;
    std::map<u64, std::vector<u64>> tb;
    for (size_t j = 0; j < S; ++j) {
        u128 m = mw[j].first;
        u64 y1 = isqrt128_host(m + (u128)t1 * t1);
        std::map<u64, int> fm;
        for (u64 x : {y1 - t1, y1 + t1}) {
            for (u64 p = 2; p * p <= x; p += (p == 2 ? 1 : 2))
                while (x % p == 0) { x /= p; ++fm[p]; }
            if (x > 1) ++fm[x];
        }
        std::vector<u64> divs{1};
        for (auto& [p, e] : fm) {
            size_t sz = divs.size();
            u64 pk = 1;
            for (int k = 1; k <= e; ++k) { pk *= p; for (size_t q = 0; q < sz; ++q) divs.push_back(divs[q] * pk); }
        }
        for (u64 d : divs) {
            if ((u128)d * d >= m) continue;
            u128 e = m / d;
            if ((d ^ (u64)e) & 1) continue;
            u128 t = (e - d) / 2;
            if (t <= t2 || t > L) continue;
            auto& bs = tb[(u64)t];
            if (bs.empty()) bs.assign(Wd, 0);
            bs[j >> 6] |= 1ULL << (j & 63);
        }
    }
    std::vector<std::pair<u64, const std::vector<u64>*>> cand;
    for (auto& [t, bs] : tb) {
        int c = 0;
        for (u64 x : bs) c += __builtin_popcountll(x);
        if (c >= minMg) cand.push_back({t, &bs});
    }
    for (size_t x = 0; x < cand.size(); ++x)
        for (size_t y = x + 1; y < cand.size(); ++y) {
            std::vector<u128> common;
            for (size_t w = 0; w < Wd; ++w) {
                u64 bits = (*cand[x].second)[w] & (*cand[y].second)[w];
                while (bits) { int i = __builtin_ctzll(bits); bits &= bits - 1; common.push_back(mw[w * 64 + i].first); }
            }
            if ((int)common.size() < minMg) continue;
            lines.push_back(format_line((int)common.size(), t1, t2, cand[x].first, cand[y].first, common));
        }
}

static double now_s()
{
    using namespace std::chrono;
    return duration<double>(steady_clock::now().time_since_epoch()).count();
}

// the GPU method on the CPU: per t1, entries (m, t) sorted, runs >= 3 -> pair counts -> triangles
static void run_cpu_sort(int nth, u64 first)
{
    std::vector<std::thread> th;
    for (int i = 0; i < nth; ++i)
        th.emplace_back([=] {
            std::vector<std::pair<u128, uint32_t>> ent;
            std::vector<std::pair<u128, u64>> mw;
            std::unordered_map<u64, int> pc;
            std::vector<std::pair<uint32_t, uint32_t>> cp;
            std::vector<std::string> lines;
            for (u64 t1 = first + i; t1 < T1END; t1 += nth) {
                ent.clear();
                for (u64 t = t1 + 1; t <= Lg; ++t) {
                    m_list(t1, t, mw);
                    if ((int)mw.size() < minMg) continue;
                    for (auto& [m, w] : mw) ent.push_back({m, (uint32_t)t});
                }
                std::sort(ent.begin(), ent.end());
                u64 big = 0, npk = 0;
                for (auto& x : ent) big += (x.first >> 64) != 0;
                pc.clear();
                for (size_t s = 0; s < ent.size();) {
                    size_t e = s;
                    while (e < ent.size() && ent[e].first == ent[s].first) ++e;
                    if (e - s >= 3) {
                        npk += (e - s) * (e - s - 1) / 2;
                        for (size_t x = s; x < e; ++x)
                            for (size_t y = x + 1; y < e; ++y) ++pc[((u64)ent[x].second << TB) | ent[y].second];
                    }
                    s = e;
                }
                cp.clear();
                for (auto& [k, c] : pc)
                    if (c >= minMg) cp.push_back({(uint32_t)(k >> TB), (uint32_t)(k & TMASK)});
                c_ent += ent.size();
                c_big += big;
                c_pk += npk;
                c_cand += cp.size();
                lines.clear();
                close_triangles(t1, cp, lines);
                emit(lines);
            }
        });
    for (auto& x : th) x.join();
}

static void run_cpu_pairs(int nth, u64 first)
{
    std::vector<std::thread> th;
    for (int i = 0; i < nth; ++i)
        th.emplace_back([=] {
            std::vector<std::string> lines;
            for (u64 t2 = first + 1 + i; t2 <= Lg; t2 += nth) {
                lines.clear();
                for (u64 t1 = first; t1 < t2 && t1 < T1END; ++t1) cpu_pair(t1, t2, lines);
                emit(lines);
            }
        });
    for (auto& x : th) x.join();
}

int main(int argc, char** argv)
{
    if (argc < 3) {
        fprintf(stderr, "usage: %s L minM [--start T1] [--end T1] [--ckpt FILE] [--cpu N | --cpu-pairs N]\n", argv[0]);
        return 1;
    }
    Lg = strtoull(argv[1], 0, 10);
    minMg = atoi(argv[2]);
    u64 first = 0;      // first t1
    u64 last = ~0ULL;   // t1 < last (band runs for cross-checks)
    const char* ckpt = nullptr;
    int cpu_sort = 0, cpu_pairs = 0;
    u64 ecap = 25000000ULL, pcap = 60000000ULL;
    for (int i = 3; i < argc; ++i) {
        if (!strcmp(argv[i], "--start") && i + 1 < argc) first = strtoull(argv[++i], 0, 10);
        else if (!strcmp(argv[i], "--end") && i + 1 < argc) last = strtoull(argv[++i], 0, 10);
        else if (!strcmp(argv[i], "--ckpt") && i + 1 < argc) ckpt = argv[++i];
        else if (!strcmp(argv[i], "--cpu") && i + 1 < argc) cpu_sort = atoi(argv[++i]);
        else if (!strcmp(argv[i], "--cpu-pairs") && i + 1 < argc) cpu_pairs = atoi(argv[++i]);
        else if (!strcmp(argv[i], "--ecap") && i + 1 < argc) ecap = strtoull(argv[++i], 0, 10);
        else if (!strcmp(argv[i], "--pcap") && i + 1 < argc) pcap = strtoull(argv[++i], 0, 10);
        else { fprintf(stderr, "unknown argument %s\n", argv[i]); return 1; }
    }
    // m < L^4/4 must fit 8 high bits (m < 2^72, so L < 370000); t in 21 bits; <= 65535 rows per chunk
    if (Lg < 3 || minMg < 2 || Lg > 360000) { fprintf(stderr, "need 3 <= L <= 360000, minM >= 2\n"); return 1; }
    T1END = std::min<u64>(last, Lg - 2);  // t1 runs over first .. T1END - 1 (t1 <= L - 3)
    double t0 = now_s();
    sieve(2 * Lg + 2);

    if (cpu_sort > 0 || cpu_pairs > 0) {
        if (cpu_sort) run_cpu_sort(cpu_sort, first);
        else run_cpu_pairs(cpu_pairs, first);
        fprintf(stderr, "L=%llu minM=%d CPU %s threads=%d  lines=%llu  >=3:%llu >=4:%llu >=5:%llu >=6:%llu  proposals %llu (confirmed %llu)  wall %.2f s\n",
                Lg, minMg, cpu_sort ? "sort-method" : "pair-method", cpu_sort ? cpu_sort : cpu_pairs, (u64)nlines,
                (u64)cnt3, (u64)cnt4, (u64)cnt5, (u64)cnt6, (u64)nprop, (u64)nconf, now_s() - t0);
        if (cpu_sort)
            fprintf(stderr, "  entries %llu (with m >= 2^64: %llu)  pair keys %llu  candidate pairs %llu\n", (u64)c_ent,
                    (u64)c_big, (u64)c_pk, (u64)c_cand);
        return 0;
    }

    cudaDeviceProp prop;
    CHECK(cudaGetDeviceProperties(&prop, 0));
    uint32_t* d_spf;
    CHECK(cudaMalloc(&d_spf, spf.size() * sizeof(uint32_t)));
    CHECK(cudaMemcpy(d_spf, spf.data(), spf.size() * sizeof(uint32_t), cudaMemcpyHostToDevice));

    u64 *klo, *khi, *klo2, *khi_g, *khi2, *pk, *pk2, *cand;
    uint32_t *tv, *idx0, *idx1, *idx2;
    unsigned long long *d_cnt, *d_pn, *d_cn;
    const u64 ccap = 1ULL << 22;
    CHECK(cudaMalloc(&klo, ecap * 8));
    CHECK(cudaMalloc(&khi, ecap * 8));
    CHECK(cudaMalloc(&klo2, ecap * 8));
    CHECK(cudaMalloc(&khi_g, ecap * 8));
    CHECK(cudaMalloc(&khi2, ecap * 8));
    CHECK(cudaMalloc(&tv, ecap * 4));
    CHECK(cudaMalloc(&idx0, ecap * 4));
    CHECK(cudaMalloc(&idx1, ecap * 4));
    CHECK(cudaMalloc(&idx2, ecap * 4));
    CHECK(cudaMalloc(&pk, pcap * 8));
    CHECK(cudaMalloc(&pk2, pcap * 8));
    CHECK(cudaMalloc(&cand, ccap * 8));
    CHECK(cudaMalloc(&d_cnt, 8));
    CHECK(cudaMalloc(&d_pn, 8));
    CHECK(cudaMalloc(&d_cn, 8));
    size_t tmp1 = 0, tmp2 = 0, tmp3 = 0;
    CHECK(cub::DeviceRadixSort::SortPairs(nullptr, tmp1, klo, klo2, idx0, idx1, (int)ecap));
    CHECK(cub::DeviceRadixSort::SortPairs(nullptr, tmp2, khi_g, khi2, idx1, idx2, (int)ecap, 0, 24));
    CHECK(cub::DeviceRadixSort::SortKeys(nullptr, tmp3, pk, pk2, (int)pcap, 0, 64));
    size_t tmpb = std::max({tmp1, tmp2, tmp3});
    void* d_tmp;
    CHECK(cudaMalloc(&d_tmp, tmpb));
    size_t freeb, totalb;
    CHECK(cudaMemGetInfo(&freeb, &totalb));
    fprintf(stderr, "GPU %s: buffers for %llu entries, %llu pair keys; %.2f GiB of %.2f GiB still free\n", prop.name,
            ecap, pcap, freeb / 1073741824.0, totalb / 1073741824.0);

    const int SM = prop.multiProcessorCount;
    const int GB = SM * 8;
    double gpu_s = 0, host_s = 0, last_report = now_s();
    double e_row = 0, p_row = 0;  // entries and pair keys per t1 row, measured
    u64 entries_total = 0, pairs_total = 0, cands_total = 0, chunks = 0, redo = 0;
    std::vector<u64> hc;
    cudaEvent_t e0, e1;
    CHECK(cudaEventCreate(&e0));
    CHECK(cudaEventCreate(&e1));

    u64 t1 = first;
    while (t1 < T1END) {
        u64 rows = 4;
        if (e_row > 0) rows = (u64)std::min(0.6 * ecap / e_row, 0.6 * pcap / std::max(p_row, 1.0));
        rows = std::max<u64>(1, std::min<u64>({rows, 65535, T1END - t1}));
        u64 n = 0, np = 0, nc = 0;
        float ms = 0;
        for (;;) {
            CHECK(cudaEventRecord(e0));
            CHECK(cudaMemset(d_cnt, 0, 8));
            CHECK(cudaMemset(d_pn, 0, 8));
            CHECK(cudaMemset(d_cn, 0, 8));
            const u64 tiles = (Lg - t1 + 255) / 256;
            const u64 gx = std::max<u64>(1, std::min<u64>(tiles, ((u64)SM * 16 + rows - 1) / rows));
            gen_kernel<<<dim3((unsigned)gx, (unsigned)rows), 256>>>((uint32_t)t1, (uint32_t)Lg, minMg, d_spf, klo, khi, tv, d_cnt, ecap);
            CHECK(cudaGetLastError());
            CHECK(cudaMemcpy(&n, d_cnt, 8, cudaMemcpyDeviceToHost));
            bool over = n > ecap;
            if (!over && n >= 3) {
                iota_kernel<<<GB, 256>>>(idx0, n);
                CHECK(cub::DeviceRadixSort::SortPairs(d_tmp, tmpb, klo, klo2, idx0, idx1, (int)n));
                gather_kernel<<<GB, 256>>>(khi, idx1, khi_g, n);
                int hib = 8;
                while ((1ULL << (hib - 8)) < rows) ++hib;
                CHECK(cub::DeviceRadixSort::SortPairs(d_tmp, tmpb, khi_g, khi2, idx1, idx2, (int)n, 0, hib));
                pairs_kernel<<<GB, 256>>>(n, idx2, klo, khi, tv, pk, d_pn, pcap);
                CHECK(cudaGetLastError());
                CHECK(cudaMemcpy(&np, d_pn, 8, cudaMemcpyDeviceToHost));
                over = np > pcap;
                if (!over && np >= (u64)minMg) {
                    int kb = 2 * TB;
                    while ((1ULL << (kb - 2 * TB)) < rows) ++kb;
                    CHECK(cub::DeviceRadixSort::SortKeys(d_tmp, tmpb, pk, pk2, (int)np, 0, kb));
                    cand_kernel<<<GB, 256>>>(np, pk2, minMg, cand, d_cn, ccap);
                    CHECK(cudaGetLastError());
                    CHECK(cudaMemcpy(&nc, d_cn, 8, cudaMemcpyDeviceToHost));
                    if (nc > ccap) { fprintf(stderr, "candidate buffer overflow at t1=%llu\n", t1); return 7; }
                }
            }
            CHECK(cudaEventRecord(e1));
            CHECK(cudaEventSynchronize(e1));
            CHECK(cudaEventElapsedTime(&ms, e0, e1));
            gpu_s += ms / 1000.0;
            if (!over) break;
            ++redo;
            if (rows == 1) {
                fprintf(stderr, "t1=%llu alone exceeds the buffers (%llu entries, %llu pair keys); raise --ecap/--pcap\n", t1, n, np);
                return 6;
            }
            e_row = std::max(e_row, (double)n / rows);
            if (np) p_row = std::max(p_row, (double)np / rows);
            rows = std::max<u64>(1, rows / 2);
            n = np = nc = 0;
        }
        hc.resize(nc);
        if (nc) CHECK(cudaMemcpy(hc.data(), cand, nc * 8, cudaMemcpyDeviceToHost));

        double h0 = now_s();
        std::sort(hc.begin(), hc.end());  // by row, then ta, then tb
        std::vector<std::string> lines;
        std::vector<std::pair<uint32_t, uint32_t>> cp;
        for (size_t s = 0; s < hc.size();) {
            const u64 row = hc[s] >> (2 * TB);
            size_t e = s;
            cp.clear();
            while (e < hc.size() && (hc[e] >> (2 * TB)) == row) {
                cp.push_back({(uint32_t)((hc[e] >> TB) & TMASK), (uint32_t)(hc[e] & TMASK)});
                ++e;
            }
            close_triangles(t1 + row, cp, lines);
            s = e;
        }
        emit(lines);
        host_s += now_s() - h0;

        e_row = std::max(1.0, (double)n / rows);
        p_row = std::max(1.0, (double)np / rows);
        entries_total += n;
        pairs_total += np;
        cands_total += nc;
        ++chunks;
        t1 += rows;
        if (ckpt) {
            FILE* f = fopen(ckpt, "w");
            if (f) { fprintf(f, "%llu\n", t1); fclose(f); }
        }
        if (now_s() - last_report > 30.0 || t1 >= T1END) {
            last_report = now_s();
            fprintf(stderr, "[%.0f s] t1 < %llu of %llu  chunk: %llu rows, %llu entries, %llu pair keys, %.0f ms  lines %llu\n",
                    now_s() - t0, t1, Lg, rows, n, np, ms, (u64)nlines);
        }
    }
    fprintf(stderr,
            "L=%llu minM=%d GPU %s  lines=%llu  >=3:%llu >=4:%llu >=5:%llu >=6:%llu\n"
            "  chunks %llu (redone %llu)  entries %llu  pair keys %llu  candidate pairs %llu  proposals %llu (confirmed %llu)\n"
            "  wall %.2f s  GPU %.2f s  host triangles+checks %.2f s\n",
            Lg, minMg, prop.name, (u64)nlines, (u64)cnt3, (u64)cnt4, (u64)cnt5, (u64)cnt6, chunks, redo, entries_total,
            pairs_total, cands_total, (u64)nprop, (u64)nconf, now_s() - t0, gpu_s, host_s);
    return 0;
}
