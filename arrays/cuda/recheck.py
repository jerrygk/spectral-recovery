"""Exact recheck of sqarray output lines with Python integers (math.isqrt).

usage: python recheck.py L minM FILE [--primitive JSON]

Each line "c T= t1 t2 t3 t4  M= m1 .. ms" must satisfy: c == s >= minM, 0 <= t1 < t2 < t3 < t4 <= L,
0 < m1 < ... < ms, and m_j + t_l^2 a perfect square for every j, l. With --primitive, the primitive
arrays (gcd of t1..t4 and X_j = sqrt(m_j + t1^2) equal to 1) are put in the standard form
X = sorted {t1, X_j}, D = sorted {t_l^2 - t1^2, l = 2..4} and compared with the JSON list as sets.
"""
import json
import math
import sys
from functools import reduce


def is_square(x):
    return x >= 0 and math.isqrt(x) ** 2 == x


def main():
    args = sys.argv[1:]
    prim_json = None
    if "--primitive" in args:
        i = args.index("--primitive")
        prim_json = args[i + 1]
        del args[i : i + 2]
    L, minM, path = int(args[0]), int(args[1]), args[2]
    bad, n, prims, seen = 0, 0, set(), set()
    with open(path) as f:
        for raw in f:
            line = raw.rstrip("\n")
            if not line:
                continue
            n += 1
            head, ms = line.split("  M= ")
            c_str, rest = head.split(" T= ")
            c = int(c_str)
            t = [int(x) for x in rest.split()]
            m = [int(x) for x in ms.split()]
            ok = (
                len(t) == 4
                and c == len(m) >= minM
                and 0 <= t[0] < t[1] < t[2] < t[3] <= L
                and all(x > 0 for x in m)
                and all(m[i] < m[i + 1] for i in range(len(m) - 1))
                and all(is_square(mj + tl * tl) for mj in m for tl in t)
            )
            key = tuple(t)
            if key in seen:
                ok = False
            seen.add(key)
            if not ok:
                bad += 1
                print("FAIL:", line)
                continue
            X = [math.isqrt(mj + t[0] * t[0]) for mj in m]
            if reduce(math.gcd, t + X) == 1:
                prims.add((tuple(sorted([t[0]] + X)), tuple(sorted(tl * tl - t[0] * t[0] for tl in t[1:]))))
    print(f"{path}: {n} lines, {n - bad} pass exact recheck, {bad} fail; {len(prims)} primitive")
    if prim_json:
        with open(prim_json) as f:
            ref = {(tuple(e["X"]), tuple(e["D"])) for e in json.load(f)}
        print(f"primitive vs {prim_json}: reference {len(ref)}, ours {len(prims)}, "
              f"missing {len(ref - prims)}, extra {len(prims - ref)} -> {'MATCH' if ref == prims else 'DIFFER'}")
        bad += len(ref ^ prims)
    sys.exit(1 if bad else 0)


if __name__ == "__main__":
    main()
