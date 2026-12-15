import Mathlib.CategoryTheory.Category.Basic
import Mathlib.Algebra.Group.Pi.Basic
import Mathlib.Algebra.Group.Prod
import Mathlib.Algebra.Module.ZMod
import Mathlib.FieldTheory.Finite.Trace
import Mathlib.LinearAlgebra.BilinearForm.Properties

/-!
# Cartesian difference categories and functions over a finite field (R6)

Alvarez-Picallo and Lemay, *Cartesian Difference Categories*, LMCS 17(3) 2021
(arXiv:2011.12600). Section 4.2 defines a **Cartesian difference category**: a Cartesian left
additive category with an infinitesimal extension `ε` (axioms [E.1]–[E.3]) and a difference
combinator `∂` (axioms [C∂.0]–[C∂.7]). Proposition 5.3 says that abelian groups and *arbitrary*
functions, with `ε = id` and `∂[f](x, y) = f (x + y) - f x`, form one, whose linear maps are the
group homomorphisms.

Here:
* `CartesianLeftAdditiveCategory`, `CartesianDifferenceCategory`: the definitions, with binary
  products given as data (the paper's chosen products; the terminal object, which no axiom uses,
  is omitted) and composition written diagrammatically (`f ≫ g` is the paper's `g ∘ f`);
* `AbBar`: the category of Proposition 5.3, and its instance (all axioms proved);
* `AbBar.isLinear_iff`: the linear maps (`∂[f] = π₁ ≫ f`) are exactly the additive maps;
* for a finite field `K`, the objects `K^k` (`AbBar.ofPi`): their linear maps are the
  `𝔽_p`-linear maps (`AbBar.isLinear_iff`, `AddMonoidHom.toZModLinearMap`), and the trace pairing
  `⟪x, y⟫ = Σ_i Tr_{K/𝔽_p}(x_i y_i)` gives every additive map `f : K^k → K^m` a unique adjoint
  (`exists_unique_adjoint`), which is a dagger: involutive, contravariant, identity-preserving
  (`adjoint_adjoint`, `adjoint_comp`, `adjoint_id`).

Nothing here is in mathlib (searched 2026-12-15: no Cartesian differential, difference or left
additive categories). `google-deepmind/formal-papers-2020` (directory `arxiv/2011.12600`)
formalizes the paper; it was not read (outside this session's repository scope) and is not a
dependency: whether to use it instead is open (vault `Project/Status.md`).
-/

open CategoryTheory

universe v u

namespace FiniteFields

/-- A **Cartesian left additive category** (Alvarez-Picallo–Lemay, Section 2.1, after Blute–Cockett–
Seely Definition 1.1.1 and Lemay Definition 2.3): hom-sets are commutative monoids, precomposition
preserves sums and zero, and there are binary products whose projections are additive. -/
class CartesianLeftAdditiveCategory (C : Type u) [Category.{v} C]
    [∀ X Y : C, AddCommMonoid (X ⟶ Y)] where
  /-- `h ≫ (f + g) = h ≫ f + h ≫ g` (the paper: `(f + g) ∘ h = f ∘ h + g ∘ h`). -/
  comp_add : ∀ {W X Y : C} (h : W ⟶ X) (f g : X ⟶ Y), h ≫ (f + g) = h ≫ f + h ≫ g
  comp_zero : ∀ {W X Y : C} (h : W ⟶ X), h ≫ (0 : X ⟶ Y) = 0
  /-- The chosen binary product. -/
  prod : C → C → C
  fst : ∀ {A B : C}, prod A B ⟶ A
  snd : ∀ {A B : C}, prod A B ⟶ B
  lift : ∀ {X A B : C}, (X ⟶ A) → (X ⟶ B) → (X ⟶ prod A B)
  lift_fst : ∀ {X A B : C} (f : X ⟶ A) (g : X ⟶ B), lift f g ≫ fst = f
  lift_snd : ∀ {X A B : C} (f : X ⟶ A) (g : X ⟶ B), lift f g ≫ snd = g
  hom_ext : ∀ {X A B : C} (h k : X ⟶ prod A B), h ≫ fst = k ≫ fst → h ≫ snd = k ≫ snd → h = k
  /-- The projections are additive. -/
  add_fst : ∀ {X A B : C} (f g : X ⟶ prod A B), (f + g) ≫ fst = f ≫ fst + g ≫ fst
  zero_fst : ∀ {X A B : C}, (0 : X ⟶ prod A B) ≫ fst = 0
  add_snd : ∀ {X A B : C} (f g : X ⟶ prod A B), (f + g) ≫ snd = f ≫ snd + g ≫ snd
  zero_snd : ∀ {X A B : C}, (0 : X ⟶ prod A B) ≫ snd = 0

open CartesianLeftAdditiveCategory

/-- A **Cartesian difference category** (Alvarez-Picallo–Lemay, Section 4.2): an infinitesimal
extension `ε` ([E.1]–[E.3], Section 4.1) and a difference combinator `∂` with the axioms
[C∂.0]–[C∂.7], transcribed with `f ≫ g` for the paper's `g ∘ f` and `x, y, z` generalized
elements `X ⟶ A`. -/
class CartesianDifferenceCategory (C : Type u) [Category.{v} C] [∀ X Y : C, AddCommMonoid (X ⟶ Y)]
    extends CartesianLeftAdditiveCategory C where
  ε : ∀ {X Y : C}, (X ⟶ Y) → (X ⟶ Y)
  /-- [E.1] -/
  ε_add : ∀ {X Y : C} (f g : X ⟶ Y), ε (f + g) = ε f + ε g
  ε_zero : ∀ {X Y : C}, ε (0 : X ⟶ Y) = 0
  /-- [E.2] `ε(g ∘ f) = ε(g) ∘ f` -/
  ε_comp : ∀ {X Y Z : C} (f : X ⟶ Y) (g : Y ⟶ Z), ε (f ≫ g) = f ≫ ε g
  /-- [E.3] -/
  ε_fst : ∀ {A B : C}, ε (fst : prod A B ⟶ A) = ε (𝟙 (prod A B)) ≫ fst
  ε_snd : ∀ {A B : C}, ε (snd : prod A B ⟶ B) = ε (𝟙 (prod A B)) ≫ snd
  /-- The difference combinator. -/
  d : ∀ {A B : C}, (A ⟶ B) → (prod A A ⟶ B)
  /-- [C∂.0] `f ∘ (x + ε y) = f ∘ x + ε(∂[f] ∘ ⟨x, y⟩)` -/
  ax0 : ∀ {X A B : C} (f : A ⟶ B) (x y : X ⟶ A), (x + ε y) ≫ f = x ≫ f + ε (lift x y ≫ d f)
  /-- [C∂.1] -/
  ax1_add : ∀ {A B : C} (f g : A ⟶ B), d (f + g) = d f + d g
  ax1_zero : ∀ {A B : C}, d (0 : A ⟶ B) = 0
  ax1_ε : ∀ {A B : C} (f : A ⟶ B), d (ε f) = ε (d f)
  /-- [C∂.2] -/
  ax2_add : ∀ {X A B : C} (f : A ⟶ B) (x y z : X ⟶ A),
    lift x (y + z) ≫ d f = lift x y ≫ d f + lift (x + ε y) z ≫ d f
  ax2_zero : ∀ {X A B : C} (f : A ⟶ B) (x : X ⟶ A), lift x 0 ≫ d f = 0
  /-- [C∂.3] -/
  ax3_id : ∀ {A : C}, d (𝟙 A) = snd
  ax3_fst : ∀ {A B : C}, d (fst : prod A B ⟶ A) = snd ≫ fst
  ax3_snd : ∀ {A B : C}, d (snd : prod A B ⟶ B) = snd ≫ snd
  /-- [C∂.4] -/
  ax4 : ∀ {X A B : C} (f : X ⟶ A) (g : X ⟶ B), d (lift f g) = lift (d f) (d g)
  /-- [C∂.5] the chain rule `∂[g ∘ f] = ∂[g] ∘ ⟨f ∘ π₀, ∂[f]⟩` -/
  ax5 : ∀ {A B D : C} (f : A ⟶ B) (g : B ⟶ D), d (f ≫ g) = lift (fst ≫ f) (d f) ≫ d g
  /-- [C∂.6] -/
  ax6 : ∀ {X A B : C} (f : A ⟶ B) (x y z : X ⟶ A),
    lift (lift x y) (lift 0 z) ≫ d (d f) = lift (x + ε y) z ≫ d f
  /-- [C∂.7] -/
  ax7 : ∀ {X A B : C} (f : A ⟶ B) (x y z : X ⟶ A),
    lift (lift x y) (lift z 0) ≫ d (d f) = lift (lift x z) (lift y 0) ≫ d (d f)

/-- A map is **linear** in a Cartesian difference category if `∂[f] = f ∘ π₁`
(Alvarez-Picallo–Lemay, Section 4.5). -/
def CartesianDifferenceCategory.IsLinear {C : Type u} [Category.{v} C]
    [∀ X Y : C, AddCommMonoid (X ⟶ Y)] [CartesianDifferenceCategory C] {A B : C} (f : A ⟶ B) :
    Prop :=
  CartesianDifferenceCategory.d f = snd ≫ f

/-! ## The category of abelian groups and arbitrary functions (Proposition 5.3) -/

/-- `Ab̄`: objects abelian groups, morphisms arbitrary functions. -/
structure AbBar : Type (u + 1) where
  /-- The underlying type. -/
  carrier : Type u
  [str : AddCommGroup carrier]

attribute [instance] AbBar.str

namespace AbBar

instance : CoeSort AbBar (Type u) := ⟨AbBar.carrier⟩

instance : Category AbBar where
  Hom X Y := X → Y
  id _ := id
  comp f g := g ∘ f

/-- A morphism as a function. -/
def ap {X Y : AbBar} (f : X ⟶ Y) : X → Y := f

@[simp] lemma ap_comp {X Y Z : AbBar} (f : X ⟶ Y) (g : Y ⟶ Z) (x : X) :
    ap (f ≫ g) x = ap g (ap f x) := rfl
@[simp] lemma ap_id {X : AbBar} (x : X) : ap (𝟙 X) x = x := rfl

@[ext] lemma hom_ext' {X Y : AbBar} {f g : X ⟶ Y} (h : ∀ x, ap f x = ap g x) : f = g := funext h

instance (X Y : AbBar) : AddCommMonoid (X ⟶ Y) := inferInstanceAs (AddCommMonoid (X → Y))

@[simp] lemma ap_add {X Y : AbBar} (f g : X ⟶ Y) (x : X) : ap (f + g) x = ap f x + ap g x := rfl
@[simp] lemma ap_zero {X Y : AbBar} (x : X) : ap (0 : X ⟶ Y) x = 0 := rfl

/-- The product `A × B`. -/
abbrev prod (A B : AbBar.{u}) : AbBar.{u} := ⟨A × B⟩

/-- The difference combinator `∂[f](x, y) = f (x + y) - f x`. -/
def diff {A B : AbBar} (f : A ⟶ B) : prod A A ⟶ B := fun p : A × A => ap f (p.1 + p.2) - ap f p.1

@[simp] lemma ap_diff {A B : AbBar} (f : A ⟶ B) (p : A × A) :
    ap (diff f) p = ap f (p.1 + p.2) - ap f p.1 := rfl

instance : CartesianLeftAdditiveCategory AbBar where
  comp_add _ _ _ := rfl
  comp_zero _ := rfl
  prod := prod
  fst := fun p => Prod.fst p
  snd := fun p => Prod.snd p
  lift f g := fun x => (ap f x, ap g x)
  lift_fst _ _ := rfl
  lift_snd _ _ := rfl
  hom_ext h k h1 h2 := by
    funext x
    exact Prod.ext (congrFun h1 x) (congrFun h2 x)
  add_fst _ _ := rfl
  zero_fst := rfl
  add_snd _ _ := rfl
  zero_snd := rfl

@[simp] lemma ap_fst {A B : AbBar} (p : A × B) :
    ap (CartesianLeftAdditiveCategory.fst : prod A B ⟶ A) p = p.1 := rfl
@[simp] lemma ap_snd {A B : AbBar} (p : A × B) :
    ap (CartesianLeftAdditiveCategory.snd : prod A B ⟶ B) p = p.2 := rfl
@[simp] lemma ap_lift {X A B : AbBar} (f : X ⟶ A) (g : X ⟶ B) (x : X) :
    ap (CartesianLeftAdditiveCategory.lift f g : X ⟶ prod A B) x = (ap f x, ap g x) := rfl

/-- **Proposition 5.3** of Alvarez-Picallo–Lemay: `Ab̄` with `ε = id` and
`∂[f](x, y) = f (x + y) - f x` is a Cartesian difference category. -/
instance : CartesianDifferenceCategory AbBar where
  ε f := f
  ε_add _ _ := rfl
  ε_zero := rfl
  ε_comp _ _ := rfl
  ε_fst := rfl
  ε_snd := rfl
  d := diff
  ax0 := by
    intro X A B f x y; funext a
    show ap f (ap x a + ap y a) = ap f (ap x a) + (ap f (ap x a + ap y a) - ap f (ap x a))
    abel
  ax1_add := by
    intro A B f g; funext p
    show ap f (p.1 + p.2) + ap g (p.1 + p.2) - (ap f p.1 + ap g p.1) =
      (ap f (p.1 + p.2) - ap f p.1) + (ap g (p.1 + p.2) - ap g p.1)
    abel
  ax1_zero := by
    intro A B; funext p
    show (0 : B) - 0 = 0
    exact sub_self 0
  ax1_ε _ := rfl
  ax2_add := by
    intro X A B f x y z; funext a
    show ap f (ap x a + (ap y a + ap z a)) - ap f (ap x a) =
      (ap f (ap x a + ap y a) - ap f (ap x a)) + (ap f ((ap x a + ap y a) + ap z a) - ap f (ap x a + ap y a))
    rw [add_assoc (ap x a)]
    abel
  ax2_zero := by
    intro X A B f x; funext a
    show ap f (ap x a + 0) - ap f (ap x a) = 0
    rw [add_zero, sub_self]
  ax3_id := by
    intro A; funext p
    show (p.1 + p.2) - p.1 = p.2
    abel
  ax3_fst := by
    intro A B; funext p
    show (p.1 + p.2).1 - p.1.1 = p.2.1
    rw [Prod.fst_add]; abel
  ax3_snd := by
    intro A B; funext p
    show (p.1 + p.2).2 - p.1.2 = p.2.2
    rw [Prod.snd_add]; abel
  ax4 := by
    intro X A B f g; funext p
    rfl
  ax5 := by
    intro A B D f g; funext p
    show ap g (ap f (p.1 + p.2)) - ap g (ap f p.1) =
      ap g (ap f p.1 + (ap f (p.1 + p.2) - ap f p.1)) - ap g (ap f p.1)
    rw [add_sub_cancel]
  ax6 := by
    intro X A B f x y z; funext a
    show (ap f ((ap x a + 0) + (ap y a + ap z a)) - ap f (ap x a + 0)) -
        (ap f (ap x a + ap y a) - ap f (ap x a)) =
      ap f ((ap x a + ap y a) + ap z a) - ap f (ap x a + ap y a)
    rw [add_zero, add_assoc (ap x a)]
    abel
  ax7 := by
    intro X A B f x y z; funext a
    show (ap f ((ap x a + ap z a) + (ap y a + 0)) - ap f (ap x a + ap z a)) -
        (ap f (ap x a + ap y a) - ap f (ap x a)) =
      (ap f ((ap x a + ap y a) + (ap z a + 0)) - ap f (ap x a + ap y a)) -
        (ap f (ap x a + ap z a) - ap f (ap x a))
    rw [add_zero, add_zero, add_right_comm (ap x a) (ap z a)]
    abel

open CartesianDifferenceCategory in
/-- In `Ab̄` the linear maps are exactly the group homomorphisms (Alvarez-Picallo–Lemay,
Section 5.2, after Proposition 5.3). -/
theorem isLinear_iff {A B : AbBar} (f : A ⟶ B) :
    IsLinear f ↔ ∃ φ : A →+ B, ⇑φ = ap f := by
  constructor
  · intro h
    have hd : ∀ x y : A, ap f (x + y) - ap f x = ap f y := fun x y => congrFun h (x, y)
    refine ⟨AddMonoidHom.mk' (ap f) fun x y => ?_, rfl⟩
    have := hd x y
    rw [sub_eq_iff_eq_add] at this
    rw [this, add_comm]
  · rintro ⟨φ, hφ⟩
    ext p
    change ap f (p.1 + p.2) - ap f p.1 = ap f p.2
    rw [← hφ, map_add, add_sub_cancel_left]

/-! ## Functions between `K^k` over a finite field -/

/-- The object `K^k` of `Ab̄`. Maps between such objects are all functions `K^k → K^m`; they form
a full subcategory closed under products (`K^k × K^m ≅ K^(k+m)`, not formalized here). -/
def ofPi (K : Type u) [Field K] (k : ℕ) : AbBar.{u} := ⟨Fin k → K⟩

end AbBar

/-! ## The trace pairing as a dagger on the linear maps -/

namespace TracePairing

variable (K : Type*) [Field K] [Finite K] [Algebra (ZMod (ringChar K)) K]

/-- `ringChar K` is prime (local instance: `ZMod (ringChar K)` is then a field). -/
theorem fact_ringChar_prime : Fact (ringChar K).Prime := ⟨CharP.char_is_prime K _⟩

attribute [local instance] fact_ringChar_prime

/-- The trace pairing `⟪x, y⟫ = Σ_i Tr_{K/𝔽_p}(x_i y_i)` on `K^k`, as an `𝔽_p`-bilinear form. -/
noncomputable def form (k : ℕ) : LinearMap.BilinForm (ZMod (ringChar K)) (Fin k → K) :=
  LinearMap.mk₂ (ZMod (ringChar K)) (fun x y => ∑ i, Algebra.trace (ZMod (ringChar K)) K (x i * y i))
    (fun x x' y => by simp [add_mul, Finset.sum_add_distrib])
    (fun c x y => by simp [Finset.mul_sum, Algebra.smul_mul_assoc])
    (fun x y y' => by simp [mul_add, Finset.sum_add_distrib])
    (fun c x y => by simp [Finset.mul_sum, Algebra.mul_smul_comm])

variable {K}

@[simp] lemma form_apply {k : ℕ} (x y : Fin k → K) :
    form K k x y = ∑ i, Algebra.trace (ZMod (ringChar K)) K (x i * y i) := rfl

lemma form_symm {k : ℕ} (x y : Fin k → K) : form K k x y = form K k y x := by
  simp [mul_comm]

/-- The trace pairing separates points (`FiniteField.trace_to_zmod_nondegenerate`,
coordinatewise). -/
theorem form_separatingLeft (k : ℕ) : (form K k).SeparatingLeft := by
  intro x hx
  by_contra hne
  obtain ⟨i, hi⟩ : ∃ i, x i ≠ 0 := Function.ne_iff.mp hne
  obtain ⟨b, hb⟩ := FiniteField.trace_to_zmod_nondegenerate K hi
  apply hb
  have := hx (Pi.single i b)
  rw [form_apply] at this
  rw [Finset.sum_eq_single i] at this
  · simpa using this
  · intro j _ hj
    simp [Pi.single_eq_of_ne hj]
  · simp

/-- The trace pairing is nondegenerate (separating on both sides; it is symmetric). -/
theorem form_nondegenerate (k : ℕ) : (form K k).Nondegenerate :=
  ⟨form_separatingLeft k, fun y hy => form_separatingLeft k y fun x => by rw [form_symm]; exact hy x⟩

/-- Every additive map `f : K^k → K^m` has a unique additive adjoint for the trace pairings:
`⟪f x, y⟫ = ⟪x, f† y⟫`. -/
theorem exists_unique_adjoint {k m : ℕ} (f : (Fin k → K) →+ (Fin m → K)) :
    ∃! g : (Fin m → K) →+ (Fin k → K), ∀ x y, form K m (f x) y = form K k x (g y) := by
  classical
  have hB := form_nondegenerate (K := K) k
  -- y ↦ (x ↦ ⟪f x, y⟫) as a linear map into the dual of K^k, then back through ⟪·, ·⟫
  let ℓ : (Fin m → K) →ₗ[ZMod (ringChar K)] Module.Dual (ZMod (ringChar K)) (Fin k → K) :=
    ((form K m).compl₁₂ (f.toZModLinearMap (ringChar K)) LinearMap.id).flip
  let g : (Fin m → K) →ₗ[ZMod (ringChar K)] (Fin k → K) :=
    ((form K k).toDual hB).symm.toLinearMap ∘ₗ ℓ
  have hg : ∀ x y, form K m (f x) y = form K k x (g y) := by
    intro x y
    have := LinearMap.BilinForm.apply_toDual_symm_apply (B := form K k) (hB := hB) (ℓ y) x
    rw [form_symm x]
    simp [g, ℓ]
  refine ⟨g.toAddMonoidHom, hg, fun g' hg' => AddMonoidHom.ext fun y => ?_⟩
  have h1 : ∀ x, form K k (g' y - g y) x = 0 := by
    intro x
    rw [form_symm, map_sub, ← hg' x y, ← hg x y, sub_self]
  exact sub_eq_zero.mp (form_separatingLeft k _ h1)

/-- The adjoint `f†` of an additive map for the trace pairings. -/
noncomputable def adjoint {k m : ℕ} (f : (Fin k → K) →+ (Fin m → K)) :
    (Fin m → K) →+ (Fin k → K) :=
  (exists_unique_adjoint f).choose

lemma adjoint_spec {k m : ℕ} (f : (Fin k → K) →+ (Fin m → K)) (x : Fin k → K) (y : Fin m → K) :
    form K m (f x) y = form K k x (adjoint f y) :=
  (exists_unique_adjoint f).choose_spec.1 x y

lemma adjoint_unique {k m : ℕ} (f : (Fin k → K) →+ (Fin m → K)) (g : (Fin m → K) →+ (Fin k → K))
    (h : ∀ x y, form K m (f x) y = form K k x (g y)) : adjoint f = g :=
  ((exists_unique_adjoint f).choose_spec.2 g h).symm

/-- `f†† = f`. -/
theorem adjoint_adjoint {k m : ℕ} (f : (Fin k → K) →+ (Fin m → K)) : adjoint (adjoint f) = f :=
  adjoint_unique _ _ fun y x => by rw [form_symm, ← adjoint_spec, form_symm]

/-- `(g ∘ f)† = f† ∘ g†`. -/
theorem adjoint_comp {k m l : ℕ} (f : (Fin k → K) →+ (Fin m → K))
    (g : (Fin m → K) →+ (Fin l → K)) : adjoint (g.comp f) = (adjoint f).comp (adjoint g) :=
  adjoint_unique _ _ fun x z => by
    simp only [AddMonoidHom.comp_apply]
    rw [adjoint_spec, adjoint_spec]

/-- `id† = id`. -/
theorem adjoint_id {k : ℕ} : adjoint (AddMonoidHom.id (Fin k → K)) = AddMonoidHom.id _ :=
  adjoint_unique _ _ fun _ _ => rfl

end TracePairing

end FiniteFields
