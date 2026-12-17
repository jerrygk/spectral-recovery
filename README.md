# Spectral recovery from decorated graph energies

This repository accompanies the preprint *Finite spectral recovery from decorated graph energies, and an arithmetic obstruction from sumsets of squares* by Guanwei Chen. It contains the paper, a Lean 4 formalisation of its main statements, and the programs that search for square arrays and verify every number in the paper.

The work was carried out from July 2026 to December 2026. This is the public release of a project developed privately, so the development history is not included.

## The question

The energy of a graph is the sum of the absolute values of its adjacency eigenvalues. In Hückel theory it is the total π-electron energy of the corresponding conjugated molecule, so a single number stands in for the whole spectrum and most of the information is lost. The paper asks how much of the spectrum can be recovered from the energies of finitely many graphs obtained from a graph `G` by decorating every vertex in the same way, and how many such energies are needed.

## Main results

1. **Recovery.** Attach `r` pendant vertices to every vertex. If two graphs on `n` vertices have equal decorated energies at `2n - 1` values of `r`, they have the same squared spectrum. If their energies also agree after every vertex is joined to all vertices of its own `r`-cycle, at `2n - 1` values `r ≥ max(3, 2n - 2)`, the two graphs are cospectral. Benzene `C6` and two disjoint triangles `2K3` show that the pendant decoration alone cannot see the signs of the eigenvalues. The same statements hold for Hermitian matrices coupled site by site to ancilla orbitals.
2. **An arithmetic obstruction.** A `(k + 2, k)` square array is a pair of integer sets `A` and `B` with `k + 2` and `k` elements such that every sum `a + b` is a perfect square. Every such array gives two star forests with different squared spectra whose decorated energies agree at `k` samples. The `(6,4)` array of Levinstein (2026) therefore shows that no recovery theorem valid for graphs of every order can use four or fewer samples. Explicit collisions at one, two, three and four samples have orders 8, 444, about 3.5 × 10⁷ and about 3.1 × 10¹⁵. The eight-vertex pair, two diamonds joined by a perfect matching between their vertices of degree two against `K_{3,4}` with a perfect matching on its four-vertex side plus an isolated vertex, collides at `r = 1`, and no one-sample collision with `r ≤ 1000` has fewer vertices.
3. **A conditional bound.** Collisions in which every square root involved is rational correspond to square arrays. Assuming the Bombieri–Lang conjecture, they exist for at most a bounded number of samples.
4. **Search.** A multithreaded search with `t ≤ 20000` finds 26 primitive `(5,4)` arrays. Written in the standard form `A = {X_i²}`, `0 ∈ B`, they include all five published arrays with `max X_i ≤ 10⁴`, and three of the 26 lie outside the range `max X_i ≤ 40000` searched before, so they are new. A complete run with `t ≤ 50000` finds exactly one `(6,4)` array, the published one, and no `(7,4)` array. A second search, written in CUDA for a GPU, reproduces the first program's output exactly at `t ≤ 8000`, where there are 2105 arrays with at least three positive `m`, finds the same single array at `t ≤ 50000`, and extends the search to `t ≤ 200000`. There it finds three further primitive `(6,4)` arrays, all outside the range searched before, and no `(7,4)` array. That nothing else exists up to `200000` rests on this one program. No `(7,4)` or `(5,5)` extension of small height exists.

## Contents

| Folder | What it holds |
|---|---|
| `paper/` | The paper (`main.tex` and `main.pdf`), its two figures with the scripts that draw them (`make_fig.py`, `make_fig2.py`), and exhaustive numerical checks over all graphs with `n ≤ 7` in Python and with `n ≤ 10` in Julia (`checks/`). |
| `HuckelRecovery/` | The Lean 4 and Mathlib project with the machine-checked proofs. |
| `arrays/` | The C++ square-array search, the CUDA search (`cuda/`), the rational-point extension search, the collision builder, independent verifiers in Python, C with GMP, and MATLAB, and a direct diagonalisation check in Fortran (`fortran/`), together with the outputs of the runs reported in the paper. |

## Formal proofs (Lean 4, Mathlib)

The toolchain is pinned to Lean v4.36.0 and Mathlib v4.36.0. With [elan](https://github.com/leanprover/elan) installed:

```
cd HuckelRecovery
lake exe cache get          # downloads precompiled Mathlib (several GB)
lake build
lake env lean Axioms.lean   # prints the axioms each main theorem depends on
```

| Theorem | Statement |
|---|---|
| `zeros_lt_card` | `∑ d_b (1 + b t)^α` (distinct `b`, `α ∉ ℕ`) has fewer zeros than terms |
| `sqrt_profile_injective` | `2n - 1` samples of `∑ √(a + 4r)` determine a multiset of size `n` |
| `signed_recovery` | `{μ²}` and `{(μ - ε)²}` with `ε ≠ 0` determine `{μ}` |
| `spectrum_from_two_probes` | the two-probe recovery theorem |
| `pair_energy`, `pair_roots` | the 2×2 block energy identity |
| `collision_of_array` | square arrays give profile collisions |
| `four_samples_insufficient` | no universal four-sample recovery theorem |
| `array1_squares` to `array6_primitive` | the three new `(5,4)` arrays and the three new `(6,4)` arrays are square arrays with distinct, primitive entries |

There is no `sorry`, and only Lean's standard axioms `propext`, `Classical.choice` and `Quot.sound` are used.

## Computation

```
cd arrays
clang++ -O3 -std=c++20 -march=native -o sqarray sqarray.cpp
./sqarray 20000 14 4          # (5,4) arrays with t <= 20000, 14 threads
clang++ -O3 -std=c++20 -march=native -o extend extend.cpp
./extend 1000000 14 0 16594560 137675520 1202947200   # rational points extending the (6,4) array
python3 collide.py            # one exact collision per array, k = 1 to 4
cc -O2 -I/opt/homebrew/include -L/opt/homebrew/lib -o verify_gmp verify_gmp.c -lgmp && ./verify_gmp
matlab -batch verify_matlab   # direct eigenvalues of decorated graphs and symbolic checks
matlab -batch verify_matlab_new   # the newer arrays and one-sample collisions
```

The GMP line assumes macOS with GMP from Homebrew. Elsewhere, drop the two path options. For `k = 1` and `k = 2` the star forests that `collide.py` builds have 13 and 725 vertices. The smaller examples in the paper come from the exhaustive Julia search (8 vertices) and from `small2.py` (444 vertices). `onesample.py` and `minbip.py` are the small one-sample searches, and `fivefive.sh` runs the `(5,5)` extension search.

The outputs of these runs, apart from the `extend` run shown above, are kept next to the code in `s2000_4x4.txt`, `s8000_4x4.txt`, `s20000.txt`, `s50000_6x4.txt`, `s200000_6x4_gpu.txt`, `primitive_5x4.json`, `collisions.json`, `gmp_verify.txt`, `matlab_verify.txt`, `matlab_verify_new.txt` and `fivefive.txt`.

Three further checks each have their own README with build commands and results.

- `arrays/cuda/` is the GPU search. It needs the CUDA toolkit and an NVIDIA GPU.
- `arrays/fortran/` diagonalises the decorated graphs of the smallest collisions directly with LAPACK.
- `paper/checks/julia/` repeats the exhaustive test of the recovery theorem for every graph with at most ten vertices and lists every one-sample collision with `r ≤ 4`. It uses only Julia's standard library, and for `n ≥ 8` it reads graphs from `geng` in [nauty](https://pallini.di.uniroma1.it).

## Building the paper

```
cd paper
pdflatex main.tex && pdflatex main.tex
```

## Credits and references

The `(5,4)` and `(6,4)` square arrays used in the paper, apart from the three new `(5,4)` arrays and the three new `(6,4)` arrays, are due to S. Levinstein. The number-theoretic input comes from the following works.

- A. Choudhry, *Integers* 26 (2026) #A66, arXiv:2508.07806. Poses the `(5,4)` problem.
- S. Levinstein, Zenodo, doi:10.5281/zenodo.24581044 (2026). Gives the `(5,4)` and `(6,4)` arrays.
- C. Elsholtz and L. Wurzinger, *Q. J. Math.* 75 (2024). A. Dujella and C. Elsholtz (2013). N. Alon, O. Angel, I. Benjamini and E. Lubetzky (2012).

## Acknowledgement

Generative AI tools assisted with writing the code in this repository.
