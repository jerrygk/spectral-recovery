import Mathlib

/-!
# Finite recovery of a Hückel spectrum from decorated total energies

Core, machine-checked statements.

* `zeros_lt_card` : a nonzero combination `∑ d_b (1 + b t)^α` (distinct `b`, `α ∉ ℕ`)
  has fewer distinct zeros than terms on its positivity domain (Rolle induction).
* `sqrt_profile_injective` : equal-size multisets `A, B ⊆ [0,∞)` with
  `∑_{a∈A} √(a + 4r) = ∑_{b∈B} √(b + 4r)` at `|A| + |B| - 1` distinct `r > 0` are equal.
* `signed_recovery` : `{μ²}` and `{(μ-ε)²}` (`ε ≠ 0`) determine the multiset `{μ}`.
* `spectrum_from_two_probes` : the combination of the two.
* `pair_energy` : the 2×2 block energy identity.
-/

open Finset

noncomputable section

namespace HuckelRecovery

/-- The shifted-power combination `∑_{b ∈ B} d b * (1 + b t)^α`. -/
def spow (B : Finset ℝ) (d : ℝ → ℝ) (α t : ℝ) : ℝ :=
  ∑ b ∈ B, d b * (1 + b * t) ^ α

/-- Positivity domain of the bases. -/
def Dom (B : Finset ℝ) (t : ℝ) : Prop := ∀ b ∈ B, 0 < 1 + b * t

lemma dom_between {B : Finset ℝ} {x y c : ℝ} (hx : Dom B x) (hy : Dom B y)
    (hc : c ∈ Set.Icc x y) : Dom B c := by
  intro b hb
  have h1 := hx b hb
  have h2 := hy b hb
  rcases le_total 0 b with h | h
  · nlinarith [mul_le_mul_of_nonneg_left hc.1 h]
  · nlinarith [mul_le_mul_of_nonpos_left hc.2 h]

lemma dom_mono {B C : Finset ℝ} (h : B ⊆ C) {t : ℝ} (ht : Dom C t) : Dom B t :=
  fun b hb => ht b (h hb)

/-- Rolle on a finite zero set: `N` zeros of `f` give at least `N - 1` zeros of `f'`
inside a convex domain on which `f` is differentiable. -/
lemma rolle_finset (P : ℝ → Prop)
    (hP : ∀ x y c, P x → P y → c ∈ Set.Icc x y → P c)
    (f f' : ℝ → ℝ) (hf : ∀ x, P x → HasDerivAt f (f' x) x) :
    ∀ Z : Finset ℝ, (∀ z ∈ Z, P z ∧ f z = 0) →
      ∃ W : Finset ℝ, Z.card ≤ W.card + 1 ∧ (∀ w ∈ W, P w ∧ f' w = 0) ∧
        ∀ w ∈ W, ∃ z ∈ Z, w < z := by
  intro Z
  induction Z using Finset.induction_on_max with
  | empty => intro _; exact ⟨∅, by simp, by simp, by simp⟩
  | insert a Z hlt ih =>
    intro hZ
    have haZ : a ∉ Z := fun h => lt_irrefl a (hlt a h)
    obtain ⟨W, hcard, hW, hWlt⟩ := ih (fun z hz => hZ z (mem_insert_of_mem hz))
    rcases Z.eq_empty_or_nonempty with hE | hne
    · subst hE
      exact ⟨∅, by simp, by simp, by simp⟩
    · set m := Z.max' hne with hm
      have hmZ : m ∈ Z := Z.max'_mem hne
      have hma : m < a := hlt m hmZ
      obtain ⟨hPm, hfm⟩ := hZ m (mem_insert_of_mem hmZ)
      obtain ⟨hPa, hfa⟩ := hZ a (mem_insert_self a Z)
      have hcont : ContinuousOn f (Set.Icc m a) := fun x hx =>
        (hf x (hP m a x hPm hPa hx)).continuousAt.continuousWithinAt
      obtain ⟨c, hc, hc0⟩ := exists_hasDerivAt_eq_zero hma hcont (hfm.trans hfa.symm)
        (fun x hx => hf x (hP m a x hPm hPa (Set.Ioo_subset_Icc_self hx)))
      have hcW : c ∉ W := by
        intro hcw
        obtain ⟨z, hz, hcz⟩ := hWlt c hcw
        have : z ≤ m := Z.le_max' z hz
        linarith [hc.1]
      refine ⟨insert c W, ?_, ?_, ?_⟩
      · rw [card_insert_of_notMem haZ, card_insert_of_notMem hcW]; omega
      · intro w hw
        rcases mem_insert.1 hw with rfl | hw
        · exact ⟨hP m a w hPm hPa (Set.Ioo_subset_Icc_self hc), hc0⟩
        · exact hW w hw
      · intro w hw
        rcases mem_insert.1 hw with rfl | hw
        · exact ⟨a, mem_insert_self a Z, hc.2⟩
        · obtain ⟨z, hz, hwz⟩ := hWlt w hw
          exact ⟨z, mem_insert_of_mem hz, hwz⟩

/-- Derivative of the reduced function `(1 + b₀ t)^(-α) * spow B' d α t`. -/
lemma hasDerivAt_reduce (B : Finset ℝ) (d : ℝ → ℝ) (α b₀ t : ℝ)
    (ht : Dom B t) (h0 : 0 < 1 + b₀ * t) :
    HasDerivAt (fun s => (1 + b₀ * s) ^ (-α) * spow B d α s)
      ((1 + b₀ * t) ^ (-α - 1) *
        spow B (fun b => d b * α * (b - b₀)) (α - 1) t) t := by
  have hlin : ∀ b : ℝ, HasDerivAt (fun s => 1 + b * s) b t := by
    intro b
    simpa using ((hasDerivAt_id t).const_mul b).const_add 1
  have hX : HasDerivAt (fun s => (1 + b₀ * s) ^ (-α))
      (b₀ * (-α) * (1 + b₀ * t) ^ (-α - 1)) t :=
    (hlin b₀).rpow_const (Or.inl h0.ne')
  have hS : HasDerivAt (fun s => spow B d α s)
      (∑ b ∈ B, d b * (b * α * (1 + b * t) ^ (α - 1))) t := by
    unfold spow
    apply HasDerivAt.fun_sum
    intro b hb
    exact ((hlin b).rpow_const (Or.inl (ht b hb).ne')).const_mul (d b)
  convert hX.mul hS using 1
  have eX : (1 + b₀ * t) ^ (-α) = (1 + b₀ * t) ^ (-α - 1) * (1 + b₀ * t) := by
    rw [← Real.rpow_add_one h0.ne']; ring_nf
  unfold spow
  rw [eX, Finset.mul_sum, Finset.mul_sum, Finset.mul_sum, ← Finset.sum_add_distrib]
  apply Finset.sum_congr rfl
  intro b hb
  have eY : (1 + b * t) ^ α = (1 + b * t) ^ (α - 1) * (1 + b * t) := by
    rw [← Real.rpow_add_one (ht b hb).ne']; ring_nf
  rw [eY]
  ring

/-- **Zero bound.** A combination `∑_{b∈B} d b (1 + b t)^α` with all `d b ≠ 0`,
`B` nonempty and `α` not a natural number has fewer distinct zeros than terms
on its positivity domain. -/
theorem zeros_lt_card :
    ∀ (B : Finset ℝ) (α : ℝ) (d : ℝ → ℝ), (∀ k : ℕ, α ≠ k) → B.Nonempty →
      (∀ b ∈ B, d b ≠ 0) →
      ∀ Z : Finset ℝ, (∀ z ∈ Z, Dom B z ∧ spow B d α z = 0) → Z.card < B.card := by
  intro B
  induction B using Finset.induction_on with
  | empty => intro _ _ _ h; exact absurd h (by simp)
  | insert b₀ B hb₀ ih =>
    intro α d hα _ hd Z hZ
    rcases B.eq_empty_or_nonempty with hE | hne
    · subst hE
      -- a single nonvanishing term has no zeros
      have : Z = ∅ := by
        apply Finset.eq_empty_of_forall_notMem
        intro z hz
        obtain ⟨hdom, hz0⟩ := hZ z hz
        have hpos : 0 < (1 + b₀ * z) ^ α := Real.rpow_pos_of_pos (hdom b₀ (by simp)) α
        have : d b₀ * (1 + b₀ * z) ^ α = 0 := by simpa [spow] using hz0
        rcases mul_eq_zero.1 this with h | h
        · exact hd b₀ (by simp) h
        · exact hpos.ne' h
      simp [this]
    · set B' := insert b₀ B
      set d' : ℝ → ℝ := fun b => d b * α * (b - b₀)
      have hα0 : α ≠ 0 := by simpa using hα 0
      -- Rolle applied to u = (1 + b₀ t)^(-α) * spow B' d α
      obtain ⟨W, hcard, hW, -⟩ := rolle_finset (Dom B')
        (fun x y c hx hy hc => dom_between hx hy hc)
        (fun s => (1 + b₀ * s) ^ (-α) * spow B' d α s)
        (fun t => (1 + b₀ * t) ^ (-α - 1) * spow B' d' (α - 1) t)
        (fun t ht => hasDerivAt_reduce B' d α b₀ t ht (ht b₀ (mem_insert_self _ _)))
        Z (fun z hz => ⟨(hZ z hz).1, by simp [(hZ z hz).2]⟩)
      have hred : ∀ t, spow B' d' (α - 1) t = spow B d' (α - 1) t := by
        intro t
        simp [spow, B', sum_insert hb₀, d']
      have hIH := ih (α - 1) d'
        (fun k hk => hα (k + 1) (by push_cast; linarith)) hne
        (fun b hb => by
          have hne' : b - b₀ ≠ 0 := sub_ne_zero.2 (fun h => hb₀ (h ▸ hb))
          exact mul_ne_zero (mul_ne_zero (hd b (mem_insert_of_mem hb)) hα0) hne')
        W (fun w hw => by
          obtain ⟨hdom, hw0⟩ := hW w hw
          refine ⟨dom_mono (subset_insert _ _) hdom, ?_⟩
          have hpos : 0 < (1 + b₀ * w) ^ (-α - 1) :=
            Real.rpow_pos_of_pos (hdom b₀ (mem_insert_self _ _)) _
          rw [← hred]
          rcases mul_eq_zero.1 hw0 with h | h
          · exact absurd h hpos.ne'
          · exact h)
      rw [card_insert_of_notMem hb₀]
      omega

/-- Sum over a multiset rewritten as a count-weighted sum over any finset containing it. -/
lemma msum_eq_finset_sum (A : Multiset ℝ) (U : Finset ℝ) (hU : ∀ a ∈ A, a ∈ U)
    (f : ℝ → ℝ) : (A.map f).sum = ∑ a ∈ U, (A.count a : ℝ) * f a := by
  rw [Finset.sum_multiset_map_count]
  simp only [nsmul_eq_mul]
  apply Finset.sum_subset
  · intro a ha; exact hU a (Multiset.mem_toFinset.1 ha)
  · intro a _ ha
    rw [Multiset.count_eq_zero.2 (fun h => ha (Multiset.mem_toFinset.2 h))]
    simp

/-- **Square-root profile identifiability.** -/
theorem sqrt_profile_injective (A B : Multiset ℝ)
    (hA : ∀ a ∈ A, 0 ≤ a) (hB : ∀ a ∈ B, 0 ≤ a)
    (hcard : Multiset.card A = Multiset.card B)
    (R : Finset ℝ) (hRpos : ∀ r ∈ R, 0 < r)
    (hR : Multiset.card A + Multiset.card B ≤ R.card + 1)
    (heq : ∀ r ∈ R, (A.map fun a => Real.sqrt (a + 4 * r)).sum
                      = (B.map fun a => Real.sqrt (a + 4 * r)).sum) :
    A = B := by
  classical
  set U := (A + B).toFinset with hUdef
  have hAU : ∀ a ∈ A, a ∈ U := fun a ha => by simp [U, ha]
  have hBU : ∀ a ∈ B, a ∈ U := fun a ha => by simp [U, ha]
  set c : ℝ → ℝ := fun a => (A.count a : ℝ) - B.count a with hc
  set S := U.filter (fun a => c a ≠ 0) with hS
  by_contra hAB
  have hSne : S.Nonempty := by
    obtain ⟨a, ha⟩ : ∃ a, A.count a ≠ B.count a := by
      by_contra h; push Not at h; exact hAB (Multiset.ext.2 h)
    refine ⟨a, ?_⟩
    have haU : a ∈ U := by
      rcases Nat.eq_zero_or_pos (A.count a) with h0 | hpos
      · have : 0 < B.count a := by omega
        exact hBU a (Multiset.count_pos.1 this)
      · exact hAU a (Multiset.count_pos.1 hpos)
    simp only [S, mem_filter, c]
    exact ⟨haU, fun h => ha (by exact_mod_cast sub_eq_zero.1 h)⟩
  have hSnonneg : ∀ a ∈ S, 0 ≤ a := by
    intro a ha
    have haU := (mem_filter.1 ha).1
    simp only [U, Multiset.mem_toFinset, Multiset.mem_add] at haU
    rcases haU with h | h
    · exact hA a h
    · exact hB a h
  -- sums over U reduce to sums over S
  have hUS : ∀ g : ℝ → ℝ, ∑ a ∈ U, c a * g a = ∑ a ∈ S, c a * g a := by
    intro g
    rw [hS, Finset.sum_filter]
    apply Finset.sum_congr rfl
    intro a _
    split_ifs with h
    · rfl
    · push Not at h; simp [h]
  have hdiff : ∀ g : ℝ → ℝ, (A.map g).sum - (B.map g).sum = ∑ a ∈ S, c a * g a := by
    intro g
    rw [msum_eq_finset_sum A U hAU, msum_eq_finset_sum B U hBU, ← hUS,
      ← Finset.sum_sub_distrib]
    apply Finset.sum_congr rfl; intro a _; simp [c]; ring
  -- zero set in the variable t = 1/(4r)
  set Z := insert (0 : ℝ) (R.image fun r => 1 / (4 * r)) with hZ
  have h0notin : (0 : ℝ) ∉ R.image fun r => 1 / (4 * r) := by
    simp only [mem_image, not_exists, not_and]
    intro r hr h
    have := hRpos r hr
    have : 0 < 1 / (4 * r) := by positivity
    linarith
  have hinj : Set.InjOn (fun r : ℝ => 1 / (4 * r)) R := by
    intro x hx y hy hxy
    have hx' := hRpos x hx; have hy' := hRpos y hy
    simp only at hxy
    field_simp at hxy
    linarith
  have hZcard : Z.card = R.card + 1 := by
    rw [hZ, card_insert_of_notMem h0notin, card_image_of_injOn hinj]
  have hzeros : ∀ z ∈ Z, Dom S z ∧ spow S c (1 / 2) z = 0 := by
    intro z hz
    rcases mem_insert.1 hz with rfl | hz
    · refine ⟨fun b _ => by simp, ?_⟩
      have h1 := hdiff (fun _ => 1)
      simp only [Multiset.map_const', Multiset.sum_replicate, nsmul_eq_mul, mul_one,
        hcard, sub_self] at h1
      simp only [spow, mul_zero, add_zero, Real.one_rpow, mul_one]
      exact h1.symm
    · obtain ⟨r, hr, rfl⟩ := mem_image.1 hz
      have hr0 := hRpos r hr
      have hpos : 0 < 1 / (4 * r) := by positivity
      refine ⟨fun b hb => by
        have := hSnonneg b hb; positivity, ?_⟩
      have h1 := hdiff (fun a => Real.sqrt (a + 4 * r))
      rw [heq r hr, sub_self] at h1
      have key : ∀ a ∈ S, Real.sqrt (a + 4 * r)
          = Real.sqrt (4 * r) * (1 + a * (1 / (4 * r))) ^ (1 / 2 : ℝ) := by
        intro a ha
        have ha0 := hSnonneg a ha
        rw [← Real.sqrt_eq_rpow, ← Real.sqrt_mul (by positivity)]
        congr 1
        field_simp
        ring
      rw [Finset.sum_congr rfl (fun a ha => by rw [key a ha])] at h1
      have hs : 0 < Real.sqrt (4 * r) := Real.sqrt_pos.2 (by positivity)
      have : Real.sqrt (4 * r) * spow S c (1 / 2) (1 / (4 * r)) = 0 := by
        rw [spow, Finset.mul_sum]
        refine Eq.trans ?_ h1.symm
        apply Finset.sum_congr rfl; intro a _; ring
      rcases mul_eq_zero.1 this with h | h
      · exact absurd h hs.ne'
      · exact h
  have hlt := zeros_lt_card S (1 / 2) c
    (fun k hk => by
      have h2 : (2 : ℝ) * k = 1 := by linarith [hk ▸ (show (1:ℝ)/2 * 2 = 1 by norm_num)]
      have h3 : (2 * k : ℕ) = 1 := by exact_mod_cast h2
      omega)
    hSne (fun a ha => (mem_filter.1 ha).2) Z hzeros
  have hSU : S.card ≤ U.card := card_filter_le _ _
  have hU : U.card ≤ Multiset.card A + Multiset.card B := by
    have := Multiset.toFinset_card_le (A + B)
    simpa [U] using this
  omega

/-- Count of a square in the image of `x ↦ (x - c)^2`. -/
lemma count_shift_sq (s : Multiset ℝ) (c y : ℝ) :
    ((s.map fun x => (x - c) ^ 2).count (y ^ 2) : ℤ)
      = if y = 0 then (s.count c : ℤ) else (s.count (c + y) : ℤ) + s.count (c - y) := by
  classical
  induction s using Multiset.induction_on with
  | empty => simp
  | cons a s ih =>
    simp only [Multiset.map_cons, Multiset.count_cons]
    push_cast
    rw [ih]
    have hiff : (y ^ 2 = (a - c) ^ 2) ↔ (c + y = a ∨ c - y = a) := by
      rw [eq_comm, sq_eq_sq_iff_eq_or_eq_neg]
      constructor
      · rintro (h | h)
        · left; linarith
        · right; linarith
      · rintro (h | h)
        · left; linarith
        · right; linarith
    by_cases hy : y = 0
    · subst hy
      simp only [ite_true]
      by_cases ha : c = a
      · subst ha; simp
      · have h0 : (0:ℝ) ≠ (a - c) ^ 2 := by
          intro h; apply ha
          have : a - c = 0 := pow_eq_zero_iff (n := 2) (by norm_num) |>.1 h.symm
          linarith
        simp [h0, ha]
    · simp only [hy, ite_false]
      by_cases h1 : c + y = a
      · have h2 : ¬ (c - y = a) := by intro h; apply hy; linarith
        have : y ^ 2 = (a - c) ^ 2 := hiff.2 (Or.inl h1)
        simp [this, h1, h2]; ring
      · by_cases h2 : c - y = a
        · have : y ^ 2 = (a - c) ^ 2 := hiff.2 (Or.inr h2)
          simp [this, h1, h2]; ring
        · have : ¬ (y ^ 2 = (a - c) ^ 2) := fun h => (hiff.1 h).elim h1 h2
          simp [this, h1, h2]

/-- Equal shifted-square images force `δ(c + y) + δ(c - y) = 0` for all `y`. -/
lemma odd_about (s t : Multiset ℝ) (c : ℝ)
    (h : s.map (fun x => (x - c) ^ 2) = t.map (fun x => (x - c) ^ 2)) (y : ℝ) :
    ((s.count (c + y) : ℤ) - t.count (c + y)) + ((s.count (c - y) : ℤ) - t.count (c - y))
      = 0 := by
  have := congrArg (fun m => (m.count (y ^ 2) : ℤ)) h
  rw [count_shift_sq, count_shift_sq] at this
  by_cases hy : y = 0
  · subst hy; simp only [ite_true, add_zero, sub_zero] at this ⊢; omega
  · simp only [hy, ite_false] at this; omega

/-- **Signed recovery.** For `ε ≠ 0`, the multisets `{μ²}` and `{(μ - ε)²}` determine `{μ}`. -/
theorem signed_recovery (s t : Multiset ℝ) (ε : ℝ) (hε : ε ≠ 0)
    (h0 : s.map (fun x => x ^ 2) = t.map (fun x => x ^ 2))
    (h1 : s.map (fun x => (x - ε) ^ 2) = t.map (fun x => (x - ε) ^ 2)) : s = t := by
  classical
  set δ : ℝ → ℤ := fun x => (s.count x : ℤ) - t.count x with hδ
  have h0' : s.map (fun x => (x - 0) ^ 2) = t.map (fun x => (x - 0) ^ 2) := by
    simpa using h0
  have odd0 : ∀ y, δ y + δ (-y) = 0 := by
    intro y; have := odd_about s t 0 h0' y; simpa [δ] using this
  have oddε : ∀ y, δ (ε + y) + δ (ε - y) = 0 := fun y => odd_about s t ε h1 y
  have per : ∀ w, δ (w + 2 * ε) = δ w := by
    intro w
    have a := oddε (w + ε)
    have b := odd0 w
    have e1 : ε + (w + ε) = w + 2 * ε := by ring
    have e2 : ε - (w + ε) = -w := by ring
    rw [e1, e2] at a
    omega
  have perk : ∀ (k : ℕ) w, δ (w + 2 * ε * k) = δ w := by
    intro k
    induction k with
    | zero => intro w; simp
    | succ k ih =>
      intro w
      have : w + 2 * ε * ((k + 1 : ℕ) : ℝ) = (w + 2 * ε * k) + 2 * ε := by push_cast; ring
      rw [this, per, ih]
  apply Multiset.ext.2
  intro w
  by_contra hw
  have hδw : δ w ≠ 0 := by simp only [δ]; omega
  set F := (s + t).toFinset
  have hmem : ∀ k : ℕ, w + 2 * ε * k ∈ F := by
    intro k
    have hk : δ (w + 2 * ε * k) ≠ 0 := by rw [perk]; exact hδw
    simp only [F, Multiset.mem_toFinset, Multiset.mem_add]
    by_contra hn
    push Not at hn
    apply hk
    simp [δ, Multiset.count_eq_zero.2 hn.1, Multiset.count_eq_zero.2 hn.2]
  have hinj : Function.Injective (fun k : ℕ => w + 2 * ε * k) := by
    intro i j hij
    simp only at hij
    have : (2 * ε) * (i : ℝ) = (2 * ε) * j := by linarith
    have h2 : (2 * ε) ≠ 0 := by positivity
    exact_mod_cast mul_left_cancel₀ h2 this
  have hsub : (Finset.range (F.card + 1)).image (fun k : ℕ => w + 2 * ε * k) ⊆ F := by
    intro x hx
    obtain ⟨k, -, rfl⟩ := mem_image.1 hx
    exact hmem k
  have := card_le_card hsub
  rw [card_image_of_injective _ hinj, card_range] at this
  omega

/-- Decorated energy profile: `∑_μ √((μ - ε)² + 4 r)`. -/
def profile (ε r : ℝ) (s : Multiset ℝ) : ℝ :=
  (s.map fun μ => Real.sqrt ((μ - ε) ^ 2 + 4 * r)).sum

/-- Equal shifted profiles at `2n - 1` distinct positive points force equal
shifted-square multisets. -/
theorem shifted_squares_eq (s t : Multiset ℝ) (ε : ℝ)
    (hcard : Multiset.card s = Multiset.card t)
    (R : Finset ℝ) (hRpos : ∀ r ∈ R, 0 < r)
    (hR : Multiset.card s + Multiset.card t ≤ R.card + 1)
    (heq : ∀ r ∈ R, profile ε r s = profile ε r t) :
    s.map (fun x => (x - ε) ^ 2) = t.map (fun x => (x - ε) ^ 2) := by
  apply sqrt_profile_injective _ _
    (fun a ha => by obtain ⟨x, -, rfl⟩ := Multiset.mem_map.1 ha; positivity)
    (fun a ha => by obtain ⟨x, -, rfl⟩ := Multiset.mem_map.1 ha; positivity)
    (by simpa using hcard) R hRpos (by simpa using hR)
  intro r hr
  have := heq r hr
  simpa [profile, Multiset.map_map, Function.comp_def] using this

/-- **Main theorem (spectral form).** Two equal-size real spectra are equal as multisets
as soon as their unshifted profiles agree at `2n - 1` distinct positive points and their
`ε`-shifted profiles (`ε ≠ 0`) agree at another `2n - 1` distinct positive points. -/
theorem spectrum_from_two_probes (s t : Multiset ℝ) (ε : ℝ) (hε : ε ≠ 0)
    (hcard : Multiset.card s = Multiset.card t)
    (R₀ R₁ : Finset ℝ) (h₀pos : ∀ r ∈ R₀, 0 < r) (h₁pos : ∀ r ∈ R₁, 0 < r)
    (hR₀ : Multiset.card s + Multiset.card t ≤ R₀.card + 1)
    (hR₁ : Multiset.card s + Multiset.card t ≤ R₁.card + 1)
    (h₀ : ∀ r ∈ R₀, profile 0 r s = profile 0 r t)
    (h₁ : ∀ r ∈ R₁, profile ε r s = profile ε r t) : s = t := by
  have e0 := shifted_squares_eq s t 0 hcard R₀ h₀pos hR₀ h₀
  have e1 := shifted_squares_eq s t ε hcard R₁ h₁pos hR₁ h₁
  exact signed_recovery s t ε hε (by simpa using e0) e1

/-- **2×2 block energy.** If `λ₁, λ₂` are the eigenvalues of `[[μ, √r], [√r, ε]]`
(sum `μ + ε`, product `μ ε - r`) and `μ ε ≤ r`, then `|λ₁| + |λ₂| = √((μ - ε)² + 4 r)`. -/
theorem pair_energy (μ ε r l₁ l₂ : ℝ) (hr : μ * ε ≤ r)
    (hsum : l₁ + l₂ = μ + ε) (hprod : l₁ * l₂ = μ * ε - r) :
    |l₁| + |l₂| = Real.sqrt ((μ - ε) ^ 2 + 4 * r) := by
  have hneg : l₁ * l₂ ≤ 0 := by linarith
  have habs : |l₁| + |l₂| = |l₁ - l₂| := by
    rcases le_total 0 l₁ with h1 | h1 <;> rcases le_total 0 l₂ with h2 | h2
    · have : l₁ * l₂ = 0 := le_antisymm hneg (mul_nonneg h1 h2)
      rcases mul_eq_zero.1 this with h | h <;> simp [abs_of_nonneg, *]
    · rw [abs_of_nonneg h1, abs_of_nonpos h2, abs_of_nonneg (by linarith)]; ring
    · rw [abs_of_nonpos h1, abs_of_nonneg h2, abs_of_nonpos (by linarith)]; ring
    · have : l₁ * l₂ = 0 := le_antisymm hneg (by nlinarith)
      rcases mul_eq_zero.1 this with h | h
      · subst h; simp [abs_of_nonpos h2]
      · subst h; simp [abs_of_nonpos h1]
  rw [habs, ← Real.sqrt_sq_eq_abs]
  congr 1
  have e : (l₁ - l₂) ^ 2 = (l₁ + l₂) ^ 2 - 4 * (l₁ * l₂) := by ring
  rw [e, hsum, hprod]; ring

/-- The two eigenvalues of `[[μ, √r], [√r, ε]]` satisfy `λ² - (μ + ε) λ + (μ ε - r) = 0`;
for `r > 0` the explicit roots realise the hypotheses of `pair_energy`. -/
theorem pair_roots (μ ε r : ℝ) (hr : 0 ≤ r) :
    let D := Real.sqrt ((μ - ε) ^ 2 + 4 * r)
    ((μ + ε + D) / 2) + ((μ + ε - D) / 2) = μ + ε ∧
    ((μ + ε + D) / 2) * ((μ + ε - D) / 2) = μ * ε - r := by
  intro D
  have hD : D ^ 2 = (μ - ε) ^ 2 + 4 * r := Real.sq_sqrt (by positivity)
  constructor
  · ring
  · nlinarith [hD]

end HuckelRecovery
