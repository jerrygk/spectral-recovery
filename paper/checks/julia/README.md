# Exhaustive checks up to ten vertices (Julia)

`exhaustive.jl` repeats the exhaustive test of the recovery theorem for every graph on `n` vertices and searches for one-sample collisions, that is, two graphs with different squared spectra whose pendant-decorated energies agree at a single `r`. It uses only Julia's standard library.

```
julia test_precision.jl                          # checks the high-precision path on known pairs
julia exhaustive.jl labelled 7                   # every labelled graph, n <= 7
geng -q 10 | julia exhaustive.jl geng 10         # one graph per isomorphism class, needs nauty
```

## How the answers are made reliable

Graphs are grouped by their exact integer characteristic polynomial, computed by the Faddeev–LeVerrier recursion, so two graphs share a class exactly when they are cospectral. Squared spectra are grouped exactly as well, through the integer polynomial whose roots are the `μ²`, obtained from `p(x)p(−x)`. No rounding of eigenvalues decides a class.

Energies are first computed in double precision from LAPACK eigenvalues, where the largest error seen is about 1e-14. Every pair closer than 1e-9 is then recomputed as `tr √(A² + 4rI)` with the matrix square root taken by the Denman–Beavers iteration in `BigFloat`, first at 128 bits and, if still closer than 2⁻⁶⁸, at 512 bits. A pair counts as tied only if it is still equal at 512 bits. A tie found this way is strong numerical evidence, and the collisions reported below were also confirmed exactly with SymPy.

## Results

The counts of graphs, spectra and graphs with a cospectral mate agree with the published enumerations (OEIS A082104, and A. E. Brouwer and E. Spence, *Electron. J. Combin.* 16 (2009) #N20), and the rows for `n ≤ 7` reproduce the table in the paper.

Theorem test, with the pendant probe at `r = 1..2n−1` and the ring probe at the `2n−1` smallest `r ≥ max(3, 2n−2)`. Rows for `n ≤ 7` come from all labelled graphs, rows for `n ≥ 8` from one graph per isomorphism class (`geng`).

| n | graphs | spectra | squared spectra | graphs with a cospectral mate | pairs of distinct spectra | unseparated by pendant probe | unseparated by both probes |
|---|---|---|---|---|---|---|---|
| 4 | | 11 | 11 | | 55 | 0 | 0 |
| 5 | | 33 | 33 | | 528 | 0 | 0 |
| 6 | | 151 | 150 | | 11,325 | 1 | 0 |
| 7 | | 988 | 982 | | 487,578 | 6 | 0 |
| 8 | 12,346 | 11,453 | 11,407 | 1,722 | 65,579,878 | 48 | 0 |
| 9 | 274,668 | 247,357 | 246,990 | 51,039 | 30,592,619,046 | 381 | 0 |
| 10 | 12,005,168 | 10,608,128 | 10,603,227 | 2,560,606 | 56,266,184,528,128 | 5,089 | 0 |

Every pair of graphs with different spectra on at most ten vertices is separated by the two probes together, and the pendant probe alone fails exactly on the pairs with equal squared spectra. Runs: `results_labelled_n4.txt` to `results_labelled_n7.txt`, `results_n8.txt` to `results_n10.txt`. The `n = 10` run takes about six minutes with `julia -t 14` on an M4 Pro.

## One-sample collisions

A one-sample collision is a pair of graphs with different squared spectra whose pendant-decorated energies agree at a single `r`. The table covers `r = 1..4`, which is the default. A third argument widens the range, and `julia -t 14 exhaustive.jl labelled 7 1000` finds no one-sample collision on seven or fewer vertices for any `r ≤ 1000` (output in `results_labelled_n7_r1000.txt`, which takes under two minutes). Near ties become closer as `r` grows, but at `r = 1000` the closest pair still differs by about 7.6e-21 at 512 bits, far above the working precision.

| n | r = 1 | r = 2 | r = 3 | r = 4 |
|---|---|---|---|---|
| ≤ 7 | 0 | 0 | 0 | 0 |
| 8 | 1 | 0 | 0 | 0 |
| 9 | 3 | 0 | 0 | 0 |
| 10 | 24 | 2 | 8 | 0 |

The pairs are listed in `collisions_n8.txt` to `collisions_n10.txt`, and all 38 are confirmed as exact ties by `verify_exact.py` (output in `verify_exact.txt`), which works with exact algebraic numbers throughout. It needs Python with SymPy and is run as `python3 verify_exact.py collisions_n8.txt collisions_n9.txt collisions_n10.txt`. Eighteen are settled by comparing sums of integer square roots and twenty by showing that the minimal polynomial of the difference is `x`. Counts at `n` include pairs from smaller `n` padded with isolated vertices.

So, for every `r ≤ 1000`, the smallest one-sample collision has eight vertices. One graph is two diamonds (`K4` minus an edge) joined by a perfect matching between their vertices of degree two, a cubic graph with spectrum `3, 1, (−1)⁴, ±√5`. The other is `K_{3,4}` with a perfect matching added on its four-vertex side, together with an isolated vertex, with spectrum `4, 1, 0³, (−1)², −3`. Their squared spectra `{9, 5², 1⁵}` and `{16, 9, 1³, 0³}` differ, but at `r = 1` both decorated energies equal `6 + √13 + 5√5`, the square-root classes 1, 5 and 13 balancing separately. The collision is not rational. The paper uses this pair as its one-sample example, and the eleven-vertex pair `K_{3,4} + 2K_2` and `K_{2,8} + K_1` as the smallest example among unions of complete bipartite graphs.
