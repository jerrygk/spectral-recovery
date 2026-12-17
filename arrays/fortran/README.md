# Direct diagonalisation check (Fortran)

`direct_check.f90` builds the full adjacency matrix of each decorated graph and sums the absolute values of all its eigenvalues, taken with LAPACK `dsyev`. No energy formula is used to get these numbers, so the check is independent of the formula proofs. The formula values are printed beside them only as a cross-check. A disjoint union is diagonalised one component at a time, because its spectrum is the union of the spectra of its components.

```
gfortran -O2 direct_check.f90 -framework Accelerate -o direct_check    # macOS; elsewhere use -llapack -lblas
./direct_check | tee direct_check.txt
```

The largest matrix is `K_{1,273}` with 64 leaves on every vertex, 17,810 vertices. Its matrix of doubles takes 2.5 GB and is held twice during the call, and the whole run took six minutes on an M4 Pro.

What `direct_check.txt` shows:

1. Benzene `C6` and two triangles `2K3` have equal pendant-decorated energies at all eleven samples `r = 1..11` (differences below 3e-14), while the ring decoration separates them at every `r = 10..20` (differences from 0.035 down to 0.014).
2. `K_{3,4} + 2K_2` and `K_{2,8} + K_1` have equal energies at `r = 1`, both `18 + 4√5 = 26.944271909999`, and differ at `r = 2, 3, 4`.
3. The two 444-vertex star forests have equal energies at `r = 4` (1832) and `r = 64` (7128), with differences below 1e-11, and differ by 0.296 at the off-sample `r = 5`.
4. The eight-vertex one-sample collision, two diamonds joined by a perfect matching between their vertices of degree two against `K_{3,4}` with a perfect matching on its four-vertex side plus `K_1`, has equal energies at `r = 1`, both `6 + √13 + 5√5 = 20.785891162963`, and differs at `r = 2, 3, 4`.

Every direct value agrees with the energy formula to within 2e-11.
