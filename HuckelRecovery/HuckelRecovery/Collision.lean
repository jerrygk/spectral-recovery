import Mathlib
import HuckelRecovery.Main

/-!
# Square arrays force collisions of square-root profiles

`sqProfile r P = ∑_{a ∈ P} √(a + 4r)` is the leaf-corona energy of a graph whose squared
adjacency spectrum is the multiset `P` (for a star forest, each `K_{1,m}` contributes `m`
twice and `0` exactly `m - 1` times).

* `collision_of_array` : if `k + 1` distinct positive integers `m_j` and `k` integers `t_l`
  satisfy `m_j + t_l² = y_{jl}²`, then two *different* multisets of the same size have
  equal profiles at the `k` points `r_l = t_l² / 4`.
* `four_samples_insufficient` : instantiated with the (6,4) square-sumset array, no theorem
  of the form "equal profiles at any 4 positive points force equality" can hold, in contrast
  with `sqrt_profile_injective` (2n - 1 points always suffice).
-/

open Finset

noncomputable section

namespace HuckelRecovery

/-- Leaf-corona profile of a squared spectrum. -/
def sqProfile (r : ℝ) (P : Multiset ℕ) : ℝ :=
  (P.map fun a => Real.sqrt ((a : ℝ) + 4 * r)).sum

lemma sqProfile_add (r : ℝ) (P Q : Multiset ℕ) :
    sqProfile r (P + Q) = sqProfile r P + sqProfile r Q := by
  simp [sqProfile]

lemma sqProfile_replicate (r : ℝ) (n a : ℕ) :
    sqProfile r (Multiset.replicate n a) = n * Real.sqrt ((a : ℝ) + 4 * r) := by
  simp [sqProfile, Multiset.map_replicate, Multiset.sum_replicate]

lemma sqProfile_sum {ι : Type*} (s : Finset ι) (r : ℝ) (f : ι → Multiset ℕ) :
    sqProfile r (∑ i ∈ s, f i) = ∑ i ∈ s, sqProfile r (f i) := by
  classical
  induction s using Finset.induction_on with
  | empty => simp [sqProfile]
  | insert a s ha ih => rw [sum_insert ha, sum_insert ha, sqProfile_add, ih]

/-- **Arrays give collisions.** -/
theorem collision_of_array {k : ℕ} (m : Fin (k + 1) → ℕ) (hm : Function.Injective m)
    (hpos : ∀ j, 0 < m j) (t : Fin k → ℕ) (y : Fin (k + 1) → Fin k → ℕ)
    (hy : ∀ j l, m j + t l ^ 2 = y j l ^ 2) :
    ∃ P Q : Multiset ℕ, P ≠ Q ∧ Multiset.card P = Multiset.card Q ∧
      ∀ l, sqProfile ((t l : ℝ) ^ 2 / 4) P = sqProfile ((t l : ℝ) ^ 2 / 4) Q := by
  classical
  -- square integer matrix: rows l < k carry (y j l - t l), the last row is zero
  let N : Matrix (Fin (k + 1)) (Fin (k + 1)) ℤ := fun i j =>
    if h : i.val < k then (y j ⟨i.val, h⟩ : ℤ) - t ⟨i.val, h⟩ else 0
  have hdet : N.det = 0 := by
    apply Matrix.det_eq_zero_of_row_eq_zero (Fin.last k)
    intro j; simp [N]
  obtain ⟨v, hv0, hv⟩ := Matrix.exists_mulVec_eq_zero_iff.2 hdet
  have hrel : ∀ l : Fin k, ∑ j, ((y j l : ℤ) - t l) * v j = 0 := by
    intro l
    have := congrFun hv (Fin.castSucc l)
    simpa [N, Matrix.mulVec, dotProduct, Fin.castSucc] using this
  let vp : Fin (k + 1) → ℕ := fun j => (v j).toNat
  let vn : Fin (k + 1) → ℕ := fun j => (-v j).toNat
  let P : Multiset ℕ := (∑ j, Multiset.replicate (vp j) (m j)) + Multiset.replicate (∑ j, vn j) 0
  let Q : Multiset ℕ := (∑ j, Multiset.replicate (vn j) (m j)) + Multiset.replicate (∑ j, vp j) 0
  have hsplit : ∀ j, ((vp j : ℤ) - vn j) = v j := by
    intro j; simp only [vp, vn]; omega
  refine ⟨P, Q, ?_, ?_, ?_⟩
  · -- P ≠ Q: compare the multiplicity of m j for some j with v j ≠ 0
    obtain ⟨j, hj⟩ : ∃ j, v j ≠ 0 := by
      by_contra h; push Not at h; exact hv0 (funext h)
    intro hPQ
    have hc := congrArg (Multiset.count (m j)) hPQ
    have hcount : ∀ (u : Fin (k + 1) → ℕ),
        Multiset.count (m j) (∑ i, Multiset.replicate (u i) (m i)) = u j := by
      intro u
      rw [Multiset.count_sum', Finset.sum_eq_single j]
      · simp
      · intro i _ hij
        rw [Multiset.count_replicate]
        simp [hm.ne hij]
      · simp
    have h0 : ∀ n, Multiset.count (m j) (Multiset.replicate n 0) = 0 := by
      intro n; rw [Multiset.count_replicate]; simp [(hpos j).ne]
    simp only [P, Q, Multiset.count_add, hcount, h0, add_zero] at hc
    have := hsplit j
    omega
  · simp [P, Q, Multiset.card_sum, add_comm]
  · intro l
    have ht0 : Real.sqrt ((0 : ℕ) + 4 * ((t l : ℝ) ^ 2 / 4)) = t l := by
      rw [show ((0 : ℕ) : ℝ) + 4 * ((t l : ℝ) ^ 2 / 4) = (t l : ℝ) ^ 2 by push_cast; ring]
      exact Real.sqrt_sq (Nat.cast_nonneg _)
    have hyj : ∀ j, Real.sqrt ((m j : ℝ) + 4 * ((t l : ℝ) ^ 2 / 4)) = y j l := by
      intro j
      have hR : (m j : ℝ) + 4 * ((t l : ℝ) ^ 2 / 4) = (y j l : ℝ) ^ 2 := by
        have h : ((m j + t l ^ 2 : ℕ) : ℝ) = ((y j l ^ 2 : ℕ) : ℝ) := by rw [hy j l]
        push_cast at h; linarith
      rw [hR]; exact Real.sqrt_sq (Nat.cast_nonneg _)
    simp only [P, Q, sqProfile_add, sqProfile_sum, sqProfile_replicate, hyj, ht0]
    have hr := congrArg (fun z : ℤ => (z : ℝ)) (hrel l)
    push_cast at hr
    have hv' : ∀ j, (v j : ℝ) = (vp j : ℝ) - (vn j : ℝ) := by
      intro j; have := hsplit j; exact_mod_cast this.symm
    simp only [hv'] at hr
    push_cast
    rw [← sub_eq_zero]
    have e1 : ∑ j, ((y j l : ℝ) - t l) * ((vp j : ℝ) - vn j)
        = ∑ j, (vp j : ℝ) * y j l - ∑ j, (vn j : ℝ) * y j l
          - (∑ j, (vp j : ℝ)) * t l + (∑ j, (vn j : ℝ)) * t l := by
      rw [Finset.sum_mul, Finset.sum_mul, ← Finset.sum_sub_distrib, ← Finset.sum_sub_distrib,
        ← Finset.sum_add_distrib]
      apply Finset.sum_congr rfl; intro j _; ring
    linarith [e1, hr]

/-- The (6,4) square-sumset array, normalised: `m_j + t_l² = y_{jl}²`. -/
def m4 : Fin 5 → ℕ := ![10046592, 24561225, 115706752, 281637972, 564578560]
def t4 : Fin 4 → ℕ := ![2988, 5052, 12108, 34812]
def y4 : Fin 5 → Fin 4 → ℕ :=
  ![![4356, 5964, 12516, 34956],
    ![5787, 7077, 13083, 35163],
    ![11164, 11884, 16196, 36436],
    ![17046, 17526, 20694, 38646],
    ![23948, 24292, 26668, 42148]]

lemma hy4 : ∀ j l, m4 j + t4 l ^ 2 = y4 j l ^ 2 := by
  intro j l; fin_cases j <;> fin_cases l <;> decide

lemma m4_inj : Function.Injective m4 := by
  intro i j h; fin_cases i <;> fin_cases j <;> simp_all [m4]

/-- **Four samples never suffice universally.** -/
theorem four_samples_insufficient :
    ¬ ∀ (P Q : Multiset ℕ), Multiset.card P = Multiset.card Q →
        ∀ R : Finset ℝ, R.card = 4 → (∀ r ∈ R, 0 < r) →
          (∀ r ∈ R, sqProfile r P = sqProfile r Q) → P = Q := by
  intro H
  obtain ⟨P, Q, hne, hcard, hprof⟩ :=
    collision_of_array m4 m4_inj (by intro j; fin_cases j <;> decide) t4 y4 hy4
  let R : Finset ℝ := Finset.univ.image fun l : Fin 4 => ((t4 l : ℝ) ^ 2 / 4)
  have hR : R.card = 4 := by
    simp only [R]
    rw [Finset.card_image_of_injective]
    · simp
    · intro a b hab
      simp only at hab
      have : ((t4 a : ℝ)) ^ 2 = (t4 b : ℝ) ^ 2 := by linarith
      fin_cases a <;> fin_cases b <;> first | rfl | norm_num [t4] at this
  apply hne
  apply H P Q hcard R hR
  · intro r hr
    obtain ⟨l, -, rfl⟩ := Finset.mem_image.1 hr
    have : 0 < t4 l := by fin_cases l <;> decide
    positivity
  · intro r hr
    obtain ⟨l, -, rfl⟩ := Finset.mem_image.1 hr
    exact hprof l

end HuckelRecovery
