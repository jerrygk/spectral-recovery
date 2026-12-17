"""Exact check, with SymPy, of the one-sample collisions found by exhaustive.jl.

    python verify_exact.py collisions_n8.txt collisions_n9.txt collisions_n10.txt

For each listed pair the script builds both graphs, takes their characteristic
polynomials over the integers, and checks that the squared spectra differ. It
then checks that sum_i sqrt(mu_i^2 + 4r) is the same for both graphs, exactly:
when every mu_i^2 is an integer the two sums are compared as sums of integer
square roots, and otherwise SymPy computes the minimal polynomial of their
difference, which is x exactly when the difference is zero.
"""
import ast
import sys

import sympy as sp

x = sp.symbols("x")


def adjacency(n, edges):
    A = sp.zeros(n, n)
    for i, j in edges:
        A[i - 1, j - 1] = A[j - 1, i - 1] = 1
    return A


def squared_spectrum(A):
    """Multiset of mu^2 as {value: multiplicity}, values exact."""
    roots = sp.roots(sp.Poly(A.charpoly(x).as_expr(), x))
    if sum(roots.values()) != A.shape[0]:
        return None
    out = {}
    for mu, m in roots.items():
        v = sp.radsimp(sp.expand(mu**2))      # exact; no numerical identification
        out[v] = out.get(v, 0) + m
    return out


def energy(sq, r):
    return sum(m * sp.sqrt(v + 4 * r) for v, m in sq.items())


def check(n, r, e1, e2):
    A, B = adjacency(n, e1), adjacency(n, e2)
    sa, sb = squared_spectrum(A), squared_spectrum(B)
    if sa is None or sb is None:
        return "roots not found in closed form"
    if (A * A).charpoly(x).as_expr() == (B * B).charpoly(x).as_expr():
        return "FAIL: squared spectra are equal"
    diff = energy(sa, r) - energy(sb, r)          # exact expression
    if all(v.is_integer for v in list(sa) + list(sb)):
        ok = sp.simplify(sp.radsimp(diff)) == 0
        how = "integer square roots"
    else:
        ok = sp.minimal_polynomial(diff, x) == x
        how = "minimal polynomial"
    value = sp.nsimplify(sp.radsimp(energy(sa, r)))  # display only
    return ("exact tie" if ok else "FAIL: not equal") + f" ({how}), energy = {value}"


for path in sys.argv[1:]:
    n = int(path.split("_n")[1].split(".")[0])
    print(f"== {path}")
    for line in open(path):
        if line.startswith("#") or not line.strip():
            continue
        r_text, e1_text, e2_text = line.strip().split("  ")
        r = int(r_text)
        result = check(n, r, ast.literal_eval(e1_text), ast.literal_eval(e2_text))
        print(f"r = {r}: {result}")
