"""Scale factor of every line, and the planted multiples of Levinstein's (6,4) array.

usage: python planted.py L FILE

A line (c, T, M) is the k-multiple of (M/k^2, T/k) exactly when k divides every t_l and every
X_j = sqrt(m_j + t1^2); its scale factor is g = gcd(t1..t4, X_1..X_s), and g = 1 means primitive.
Levinstein's array is T = (2988, 5052, 12108, 34812), M = (10046592, 24561225, 115706752,
281637972, 564578560); for every k with 34812 k <= L the output must hold a line with T = k T
whose M contains k^2 M.
"""
import math
import sys
from functools import reduce

LEV_T = (2988, 5052, 12108, 34812)
LEV_M = (10046592, 24561225, 115706752, 281637972, 564578560)


def main():
    L, path = int(sys.argv[1]), sys.argv[2]
    lines = {}
    with open(path) as f:
        for raw in f:
            raw = raw.rstrip("\n")
            if not raw:
                continue
            head, ms = raw.split("  M= ")
            c_str, rest = head.split(" T= ")
            t = tuple(int(x) for x in rest.split())
            m = [int(x) for x in ms.split()]
            lines[t] = (int(c_str), m, raw)
    print(f"{path}: {len(lines)} distinct T")
    for t, (c, m, raw) in sorted(lines.items(), key=lambda kv: (kv[0][3], kv[0])):
        X = [math.isqrt(mj + t[0] * t[0]) for mj in m]
        g = reduce(math.gcd, list(t) + X)
        prim_t = tuple(x // g for x in t)
        print(f"  c={c}  T={t}  gcd={g}  primitive T={prim_t}")
    ok = True
    for k in range(1, L // LEV_T[3] + 1):
        t = tuple(k * x for x in LEV_T)
        want = {k * k * x for x in LEV_M}
        if t not in lines:
            print(f"  planted k={k}: MISSING T={t}")
            ok = False
        elif not want <= set(lines[t][1]):
            print(f"  planted k={k}: T={t} present but M lacks {sorted(want - set(lines[t][1]))}")
            ok = False
        else:
            print(f"  planted k={k}: present, c={lines[t][0]}  ({lines[t][2]})")
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main()
