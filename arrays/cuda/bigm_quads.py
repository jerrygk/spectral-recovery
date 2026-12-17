"""For each (t1, s) with m = s^2 - t1^2 >= 2^64 lying in three M(t) (from bigm at L), list the t's and
count all m common to the quadruple (t1, ta, tb, tc), exactly, with Python integers.

usage: python bigm_quads.py L  < bigm output lines "t1=... s=... shared by 3 t's"
"""
import math
import re
import sys


def factor(n):
    f, p = {}, 2
    while p * p <= n:
        while n % p == 0:
            f[p] = f.get(p, 0) + 1
            n //= p
        p += 1 if p == 2 else 2
    if n > 1:
        f[n] = f.get(n, 0) + 1
    return f


def divisors(f):
    ds = [1]
    for p, e in f.items():
        ds = [d * p ** k for d in ds for k in range(e + 1)]
    return ds


def m_set(t1, t):
    """M(t): all m > 0 with m + t1^2 and m + t^2 squares (divisors u < t - t1 of D, same parity)."""
    a, b = t - t1, t + t1
    D = a * b
    fa, fb = factor(a), factor(b)
    for p, e in fb.items():
        fa[p] = fa.get(p, 0) + e
    out = set()
    for u in divisors(fa):
        if u < a and (u - D // u) % 2 == 0:
            y1 = (D // u - u) // 2
            out.add(y1 * y1 - t1 * t1)
    return out


def main():
    L = int(sys.argv[1])
    for line in sys.stdin:
        mt = re.match(r"t1=(\d+) s=(\d+)", line)
        if not mt:
            continue
        t1, s = int(mt.group(1)), int(mt.group(2))
        m = s * s - t1 * t1
        ts = []
        for u in range(1, 5):
            x = t1 * t1 + u * (2 * s + u)
            r = math.isqrt(x)
            if r * r == x and t1 < r <= L and u < r - t1:
                ts.append(r)
        ts.sort()
        common = m_set(t1, ts[0]) & m_set(t1, ts[1]) & m_set(t1, ts[2])
        assert m in common
        print(f"t1={t1} T=({t1}, {ts[0]}, {ts[1]}, {ts[2]}) big m={m} (>= 2^64: {m >= 2**64}) "
              f"common m's: {len(common)}" + (f" -> {sorted(common)}" if len(common) > 1 else ""))


if __name__ == "__main__":
    main()
