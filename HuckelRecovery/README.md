# HuckelRecovery

Lean 4 + Mathlib proofs for the results of the paper in this repository.

- `HuckelRecovery/Main.lean`: zero bound for shifted fractional powers, square-root profile injectivity, signed recovery, two-probe theorem, and the 2×2 energy identity.
- `HuckelRecovery/Collision.lean`: square arrays give profile collisions, and no universal four-sample theorem exists.
- `HuckelRecovery/NewArrays.lean`: the three new primitive (5,4) square arrays and the three new primitive (6,4) square arrays, with every sum checked to be a perfect square and the entries checked to be distinct and primitive.
- `Axioms.lean`: run `lake env lean Axioms.lean` to list the axioms used.

Build with `lake exe cache get && lake build`.
