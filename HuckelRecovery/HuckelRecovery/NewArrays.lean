import Mathlib

/-!
# Three primitive (5,4) and three primitive (6,4) square-sumset arrays

Each array is in standard form `A = {X_i²}`, `B = {0} ∪ D`, with every sum `a + b` a
perfect square (twenty sums for a (5,4) array, twenty-four for a (6,4) array), the elements
of `A` and of `B` distinct, and `gcd (A ∪ B) = 1`. All six lie outside the range
`max X_i ≤ 40000` of the search reported by Levinstein (2026).
The square identities and the primitivity certificates are checked by kernel computation
(`decide`), and distinctness by `simp`.
-/

namespace HuckelRecovery.NewArrays

def nA1 : Fin 5 → ℕ := ![324, 38340864, 64770304, 1284290569, 2354966784]
def nB1 : Fin 4 → ℕ := ![0, 35069760, 151437312, 374886720]
def nR1 : Fin 5 → Fin 4 → ℕ :=
  ![![18, 5922, 12306, 19362],
    ![6192, 8568, 13776, 20328],
    ![8048, 9992, 14704, 20968],
    ![35837, 36323, 37891, 40733],
    ![48528, 48888, 50064, 52248]]

def nA2 : Fin 5 → ℕ := ![518400, 19713600, 53582400, 107744400, 1795386384]
def nB2 : Fin 4 → ℕ := ![0, 21760000, 96602625, 245846016]
def nR2 : Fin 5 → Fin 4 → ℕ :=
  ![![720, 4720, 9855, 15696],
    ![4440, 6440, 10785, 16296],
    ![7320, 8680, 12255, 17304],
    ![10380, 11380, 14295, 18804],
    ![42372, 42628, 43497, 45180]]

def nA3 : Fin 5 → ℕ := ![1742400, 8433216, 60140025, 183873600, 2385345600]
def nB3 : Fin 4 → ℕ := ![0, 12911184, 70848000, 356224000]
def nR3 : Fin 5 → Fin 4 → ℕ :=
  ![![1320, 3828, 8520, 18920],
    ![2904, 4620, 8904, 19096],
    ![7755, 8547, 11445, 20405],
    ![13560, 14028, 15960, 23240],
    ![48840, 48972, 49560, 52360]]

theorem array1_squares : ∀ i j, nA1 i + nB1 j = nR1 i j ^ 2 := by
  intro i j; fin_cases i <;> fin_cases j <;> decide
theorem array2_squares : ∀ i j, nA2 i + nB2 j = nR2 i j ^ 2 := by
  intro i j; fin_cases i <;> fin_cases j <;> decide
theorem array3_squares : ∀ i j, nA3 i + nB3 j = nR3 i j ^ 2 := by
  intro i j; fin_cases i <;> fin_cases j <;> decide

theorem array1_distinct : Function.Injective nA1 ∧ Function.Injective nB1 := by
  constructor <;> intro i j h <;> fin_cases i <;> fin_cases j <;> simp_all [nA1, nB1]
theorem array2_distinct : Function.Injective nA2 ∧ Function.Injective nB2 := by
  constructor <;> intro i j h <;> fin_cases i <;> fin_cases j <;> simp_all [nA2, nB2]
theorem array3_distinct : Function.Injective nA3 ∧ Function.Injective nB3 := by
  constructor <;> intro i j h <;> fin_cases i <;> fin_cases j <;> simp_all [nA3, nB3]

/-- Primitivity certificates: a subset of `A ∪ B` with gcd 1. -/
theorem array1_primitive : Nat.gcd (nA1 0) (nA1 3) = 1 := by decide
theorem array2_primitive : Nat.gcd (Nat.gcd (nA2 4) (nB2 1)) (nB2 2) = 1 := by decide
theorem array3_primitive :
    Nat.gcd (Nat.gcd (Nat.gcd (nA3 1) (nA3 2)) (nA3 3)) (nB3 3) = 1 := by decide

/-! ## Three primitive (6,4) arrays -/

def nA4 : Fin 6 → ℕ := ![43388569, 515971225, 3208656025, 17847624025, 39682632025, 74482597225]
def nB4 : Fin 4 → ℕ := ![0, 670142375, 9814718375, 35568830375]
def nR4 : Fin 6 → Fin 4 → ℕ :=
  ![![6587, 26712, 99288, 188712],
    ![22715, 34440, 101640, 189960],
    ![56645, 62280, 114120, 196920],
    ![133595, 136080, 166320, 231120],
    ![199205, 200880, 222480, 274320],
    ![272915, 274140, 290340, 331740]]

def nA5 : Fin 6 → ℕ := ![45158400, 251381025, 722534400, 2064793600, 4831640100, 16715904100]
def nB5 : Fin 4 → ℕ := ![0, 1396410624, 4138344000, 19532448000]
def nR5 : Fin 6 → Fin 4 → ℕ :=
  ![![6720, 37968, 64680, 139920],
    ![15855, 40593, 66255, 140655],
    ![26880, 46032, 69720, 142320],
    ![45440, 58832, 78760, 146960],
    ![69510, 78918, 94710, 156090],
    ![129290, 134582, 144410, 190390]]

def nA6 : Fin 6 → ℕ :=
  ![2294218404, 3646952100, 12881796004, 38883896100, 145467485604, 258480728100]
def nB6 : Fin 4 → ℕ := ![0, 3642792300, 18579385125, 36981093996]
def nR6 : Fin 6 → Fin 4 → ℕ :=
  ![![47898, 77052, 144477, 198180],
    ![60390, 85380, 149085, 201564],
    ![113498, 128548, 177373, 223300],
    ![197190, 206220, 239715, 275436],
    ![381402, 386148, 405027, 427140],
    ![508410, 511980, 526365, 543564]]

theorem array4_squares : ∀ i j, nA4 i + nB4 j = nR4 i j ^ 2 := by
  intro i j; fin_cases i <;> fin_cases j <;> decide
theorem array5_squares : ∀ i j, nA5 i + nB5 j = nR5 i j ^ 2 := by
  intro i j; fin_cases i <;> fin_cases j <;> decide
theorem array6_squares : ∀ i j, nA6 i + nB6 j = nR6 i j ^ 2 := by
  intro i j; fin_cases i <;> fin_cases j <;> decide

theorem array4_distinct : Function.Injective nA4 ∧ Function.Injective nB4 := by
  constructor <;> intro i j h <;> fin_cases i <;> fin_cases j <;> simp_all [nA4, nB4]
theorem array5_distinct : Function.Injective nA5 ∧ Function.Injective nB5 := by
  constructor <;> intro i j h <;> fin_cases i <;> fin_cases j <;> simp_all [nA5, nB5]
theorem array6_distinct : Function.Injective nA6 ∧ Function.Injective nB6 := by
  constructor <;> intro i j h <;> fin_cases i <;> fin_cases j <;> simp_all [nA6, nB6]

/-- Primitivity certificates: a subset of `A ∪ B` with gcd 1. -/
theorem array4_primitive : Nat.gcd (nA4 0) (nA4 2) = 1 := by decide
theorem array5_primitive : Nat.gcd (Nat.gcd (nA5 1) (nA5 3)) (nB5 1) = 1 := by decide
theorem array6_primitive : Nat.gcd (Nat.gcd (nA6 0) (nA6 2)) (nB6 2) = 1 := by decide

end HuckelRecovery.NewArrays
