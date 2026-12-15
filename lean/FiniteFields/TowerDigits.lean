/-
Tower digits are binary digits (backlog R3; DiMuro, *On On_p*, arXiv:1108.0962v3, Lemma 1.1).

The R1 data (`research/nimber_closure/`) writes an element of a finite subfield of `On₂` in a
*tower*: a finite nimber field (bits `∗2^c`, `c < A`) and generators `g₁ < ⋯ < g_k`, each a
ring of degree `u_j` over the field below it, as a nim-sum of *tower digits*
`g_k ^ e_k * ⋯ * g₁ ^ e₁ * ∗2^c` (`e_j < u_j`), ordered by `(e_k, …, e₁, c)` lexicographically.
`FiniteFields.NimberDigits` proves the order-preservation of the rank encoding for *binary*
digits. Here we close the gap: every tower digit is a single power of two, `∗2^φ`, with `φ`
strictly increasing in the tower order. Hence

* the binary digits of `∑_{s ∈ S} t s` are the image of the tower-digit set `S` under `φ`
  (`DigitSystem.Realizes.digits_sum`);
* the ordinal order is the colexicographic order of tower digits (`Realizes.sum_lt_sum_iff`);
* a reduced echelon family in tower digits is one in binary digits, so the rank encoding computed
  from tower digits is order-preserving (`Realizes.nimSum_lt_of_rank_lt`).

The one step is CombinatorialGames' `IsRing.pow_mul_eq` (itself `IsRing.eval_eq_of_lt`, which is
DiMuro's Lemma 1.1): for a ring `x` with `X ^ (e + 1) ≤ leastNoRoots x` and `y < x`, the nim
product `x ^ e * y` is the ordinal product. Its hypotheses for a concrete generator (that it is a
ring and the degree of `leastNoRoots`) are *inputs* here; for `x = ω` they are CombinatorialGames'
`proof_wanted leastNoRoots_omega0` (`ω ^ 3 = 2`).
-/
import CombinatorialGames.Nimber.SimplestExtension.Algebraic
import FiniteFields.NimberDigits

namespace FiniteFields.TowerDigits

open Ordinal Nimber Polynomial Finset Finset.Colex

/-! ### The one step -/

/-- **One generator.** If `x = ∗2^a` is a ring with `X ^ (e + 1) ≤ leastNoRoots x` and `c < a`,
then the nim product `x ^ e * ∗2^c` is the power of two `∗2^(a * e + c)`. -/
theorem pow_mul_two_opow {x : Nimber} {a c : Ordinal} {e : ℕ} (hx : IsRing x)
    (ha : x = ∗(2 ^ a)) (hl : .some (X ^ (e + 1)) ≤ leastNoRoots x) (hc : c < a) :
    x ^ e * ∗(2 ^ c) = ∗(2 ^ (a * e + c)) := by
  have hy : ∗(2 ^ c) < x := by
    rw [ha, of.lt_iff_lt]; exact (opow_lt_opow_iff_right one_lt_two).2 hc
  rw [hx.pow_mul_eq hl hy, ha]
  simp only [val_of]
  rw [← opow_natCast, ← opow_mul, ← opow_add]

/-! ### Digit systems -/

/-- A system of tower digits: an ordered index type `ι` and, for each digit, the exponent of the
power of two it stands for, strictly increasing and below `bound`. -/
structure DigitSystem (ι : Type*) [LinearOrder ι] where
  /-- The binary exponent of a tower digit: the digit is the nimber `∗2 ^ exp i`. -/
  exp : ι → Ordinal.{0}
  /-- An upper bound for the exponents. -/
  bound : Ordinal.{0}
  strictMono : StrictMono exp
  exp_lt : ∀ i, exp i < bound

namespace DigitSystem

variable {ι : Type*} [LinearOrder ι]

/-- The base: the bits `∗2^c`, `c < A`, of the finite nimber field `∗2^A` (or of `ω = ∗2^ω`). -/
def base (A : Ordinal) : DigitSystem (Set.Iio A) where
  exp := Subtype.val
  bound := A
  strictMono := Subtype.strictMono_coe _
  exp_lt i := i.2

/-- One more generator `x = ∗2^a` of degree `n`: the digits `x ^ e * d` (`e < n`, `d` a digit of
`D`), ordered by `e` first, with exponent `a * e + exp d`. Needs `D.bound ≤ a`, i.e. every digit
of `D` lies below `x`. -/
def extend (D : DigitSystem ι) (a : Ordinal) (n : ℕ) (hb : D.bound ≤ a) :
    DigitSystem (Lex (Fin n × ι)) where
  exp p := a * ((ofLex p).1 : ℕ) + D.exp (ofLex p).2
  bound := a * n
  strictMono := by
    have step : ∀ (e : ℕ) (i : ι), a * e + D.exp i < a * ((e + 1 : ℕ) : Ordinal) := fun e i => by
      rw [Nat.cast_succ, mul_add_one]
      exact (add_lt_add_iff_left _).2 ((D.exp_lt i).trans_le hb)
    rintro ⟨e, i⟩ ⟨e', i'⟩ h
    rcases (Prod.Lex.toLex_lt_toLex).1 h with h | ⟨rfl, h⟩
    · exact (step e i).trans_le ((mul_le_mul_right (Nat.cast_le.2 (Nat.succ_le_of_lt h)) _).trans
        le_self_add)
    · exact (add_lt_add_iff_left _).2 (D.strictMono h)
  exp_lt := by
    rintro ⟨e, i⟩
    show a * (e : ℕ) + D.exp i < a * n
    calc a * (e : ℕ) + D.exp i < a * (e : ℕ) + a :=
        (add_lt_add_iff_left _).2 ((D.exp_lt i).trans_le hb)
      _ = a * ((e + 1 : ℕ) : Ordinal) := by rw [Nat.cast_succ, mul_add_one]
      _ ≤ a * n := mul_le_mul_right (Nat.cast_le.2 e.2) _

theorem extend_exp (D : DigitSystem ι) (a : Ordinal) (n : ℕ) (hb : D.bound ≤ a) (e : Fin n)
    (i : ι) : (D.extend a n hb).exp (toLex (e, i)) = a * (e : ℕ) + D.exp i := rfl

/-- `t` realizes `D`: the tower digit `i` is the nimber `∗2 ^ exp i`. -/
def Realizes (D : DigitSystem ι) (t : ι → Nimber) : Prop :=
  ∀ i, t i = ∗(2 ^ D.exp i)

theorem realizes_base (A : Ordinal) : (base A).Realizes fun c => ∗(2 ^ (c : Ordinal)) :=
  fun _ => rfl

/-- **Nesting.** If `t` realizes `D` and `x = ∗2^a` is a ring with `X ^ n ≤ leastNoRoots x`
above all digits of `D`, then the nim products `x ^ e * t d` realize `D.extend a n`. -/
theorem Realizes.extend {D : DigitSystem ι} {t : ι → Nimber} (ht : D.Realizes t) {x : Nimber}
    {a : Ordinal} {n : ℕ} (hx : IsRing x) (ha : x = ∗(2 ^ a))
    (hl : .some (X ^ n) ≤ leastNoRoots x) (hb : D.bound ≤ a) :
    (D.extend a n hb).Realizes fun p => x ^ ((ofLex p).1 : ℕ) * t (ofLex p).2 := by
  rintro ⟨e, i⟩
  have hl' : .some (X ^ ((e : ℕ) + 1)) ≤ leastNoRoots x :=
    (WithTop.coe_le_coe.2 (Lex.X_pow_le_X_pow_iff.2 (Nat.succ_le_of_lt e.2))).trans hl
  show x ^ (e : ℕ) * t i = ∗(2 ^ (a * (e : ℕ) + D.exp i))
  rw [ht i, pow_mul_two_opow hx ha hl' ((D.exp_lt i).trans_le hb)]

/-! ### Tower digits versus binary digits -/

open NimberDigits

/-- **The binary digits of a sum of tower digits** are the images of the tower digits. -/
theorem Realizes.digits_sum {D : DigitSystem ι} {t : ι → Nimber} (ht : D.Realizes t)
    (S : Finset ι) : digits (∑ s ∈ S, t s).val = S.image D.exp := by
  have : ∑ s ∈ S, t s = ofDigits (S.image D.exp) := by
    rw [ofDigits, sum_image fun i _ j _ h => D.strictMono.injective h]
    exact sum_congr rfl fun i _ => ht i
  rw [this, digits_ofDigits]

/-- **The ordinal order is the colexicographic order of tower digits.** -/
theorem Realizes.sum_lt_sum_iff {D : DigitSystem ι} {t : ι → Nimber} (ht : D.Realizes t)
    (S T : Finset ι) : ∑ s ∈ S, t s < ∑ s ∈ T, t s ↔ toColex S < toColex T := by
  rw [← val.lt_iff_lt, ← digits_strictMono.lt_iff_lt]
  show toColex (digits _) < toColex (digits _) ↔ _
  rw [ht.digits_sum, ht.digits_sum, toColex_image_lt_toColex_image D.strictMono]

private theorem max'_congr {α : Type*} [LinearOrder α] {s s' : Finset α} (h : s = s')
    (hs : s.Nonempty) : s.max' hs = s'.max' (h ▸ hs) := by
  subst h; rfl

/-- **The rank encoding computed from tower digits is order-preserving.** Let `B 0, B 1, …` be
sets of tower digits forming a reduced echelon family *for the tower order* (largest digits
strictly increasing, the largest digit of `B i` in no other `B j`), e.g. the echelon basis of a
finite subfield as R1 computes it. Then the nimbers `b i = ∑_{s ∈ B i} t s` satisfy: the nim-sum
`∑_{i ∈ e} b i` increases strictly with the rank `∑_{i ∈ e} 2 ^ i`. -/
theorem Realizes.nimSum_lt_of_rank_lt {D : DigitSystem ι} {t : ι → Nimber} (ht : D.Realizes t)
    (B : ℕ → Finset ι) (hne : ∀ i, (B i).Nonempty)
    (hp : StrictMono fun i => (B i).max' (hne i))
    (hred : ∀ i j, i ≠ j → (B i).max' (hne i) ∉ B j) {e e' : Finset ℕ}
    (h : ∑ i ∈ e, (2 : ℕ) ^ i < ∑ i ∈ e', (2 : ℕ) ^ i) :
    ∑ i ∈ e, ∑ s ∈ B i, t s < ∑ i ∈ e', ∑ s ∈ B i, t s := by
  have hne' : ∀ i, (digits (∑ s ∈ B i, t s).val).Nonempty := fun i => by
    rw [ht.digits_sum]; exact (hne i).image _
  have hmax : ∀ i, (digits (∑ s ∈ B i, t s).val).max' (hne' i) = D.exp ((B i).max' (hne i)) :=
    fun i => by
      rw [max'_congr (ht.digits_sum (B i)), max'_image D.strictMono.monotone]
  refine NimberDigits.nimSum_lt_of_rank_lt (fun i => ∑ s ∈ B i, t s) hne' ?_ ?_ h
  · intro i j hij
    simp only [hmax]
    exact D.strictMono (hp hij)
  · intro i j hij
    rw [hmax, ht.digits_sum, D.strictMono.injective.mem_finset_image]
    exact hred i j hij

end DigitSystem

end FiniteFields.TowerDigits

namespace FiniteFields.TowerDigits.DigitSystem

open Ordinal Nimber Polynomial

/-- The API composes: bits below `∗2^A`, then generators `x₁ = ∗2^a₁` of degree `n₁` and
`x₂ = ∗2^a₂` of degree `n₂`, give the tower digits `x₂ ^ e₂ * (x₁ ^ e₁ * ∗2^c)`, each the power
of two `∗2^(a₂ * e₂ + (a₁ * e₁ + c))`. The side conditions `A ≤ a₁` and `a₁ * n₁ ≤ a₂` say that
each generator lies above the tower below it (`x₁ ^ n₁ ≤ x₂` as ordinals). -/
example {A a₁ a₂ : Ordinal} {n₁ n₂ : ℕ} {x₁ x₂ : Nimber}
    (h₁ : IsRing x₁) (e₁ : x₁ = ∗(2 ^ a₁)) (l₁ : .some (X ^ n₁) ≤ leastNoRoots x₁) (b₁ : A ≤ a₁)
    (h₂ : IsRing x₂) (e₂ : x₂ = ∗(2 ^ a₂)) (l₂ : .some (X ^ n₂) ≤ leastNoRoots x₂)
    (b₂ : a₁ * n₁ ≤ a₂) :
    (((base A).extend a₁ n₁ b₁).extend a₂ n₂ b₂).Realizes fun p =>
      x₂ ^ ((ofLex p).1 : ℕ) * (x₁ ^ ((ofLex (ofLex p).2).1 : ℕ) * ∗(2 ^ ((ofLex (ofLex p).2).2 :
        Ordinal))) :=
  (((realizes_base A).extend h₁ e₁ l₁ b₁).extend h₂ e₂ l₂ b₂)

end FiniteFields.TowerDigits.DigitSystem
