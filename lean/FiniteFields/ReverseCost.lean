import FiniteFields.DifferenceCategory
import Mathlib.Analysis.Calculus.FDeriv.Add
import Mathlib.Analysis.Calculus.FDeriv.Comp

/-! # Exact pullback of change costs (R19) -/

namespace FiniteFields.ReverseCost

variable {A B C V : Type*}

/-- Precomposition by the forward difference. No algebra on costs is required. -/
def pull [Add A] [Sub B] (f : A → B) (x : A) (c : B → V) (h : A) : V :=
  c (f (x + h) - f x)

theorem pull_diff {X Y : AbBar} (f : Quiver.Hom X Y)
    (x h : X) (c : Y → V) :
    pull (AbBar.ap f) x c h = c (AbBar.ap (AbBar.diff f) (x, h)) := rfl

theorem pull_id [AddCommGroup A] (x : A) (c : A → V) :
    pull id x c = c := by
  funext h
  simp [pull]

theorem pull_comp [Add A] [AddCommGroup B] [Sub C] (f : A → B) (g : B → C)
    (x : A) (c : C → V) :
    pull (g ∘ f) x c = pull f x (pull g (f x) c) := by
  funext h
  simp [pull]

theorem diagonal [AddCommGroup A] (x : A) (c : A × A → V) :
    pull (fun a => (a, a)) x c = fun h => c (h, h) := by
  funext h
  simp [pull, Prod.mk_sub_mk]

theorem cost_add [Add A] [Sub B] [Add V] (f : A → B) (x : A) (c d : B → V) :
    pull f x (c + d) = pull f x c + pull f x d := rfl

theorem cost_zero [Add A] [Sub B] [Zero V] (f : A → B) (x : A) :
    pull f x (0 : B → V) = 0 := rfl

/-- Lists retain repeated observations. The labels can have any type. -/
theorem batch {P X Y : Type*} [Add P] [AddZeroClass X] [AddCommGroup B] [AddMonoid V]
    (f : P × X → B) (loss : B → Y → V) (p u : P) (D : List (X × Y)) :
    (D.map fun z => pull f (p, z.1) (fun d => loss (f (p, z.1) + d) z.2) (u, 0)).sum =
    (D.map fun z => loss (f (p + u, z.1)) z.2).sum := by
  simp [pull, Prod.mk_add_mk]

/-- At the origin, the two axis changes cost zero but their sum costs one. -/
theorem mul_failure (K : Type*) [Field K] :
    let b := pull (fun p : K × K => p.1 * p.2) 0 id
    b ((1, 0) + (0, 1)) ≠ b (1, 0) + b (0, 1) := by
  simp [pull, Prod.mk_add_mk]

theorem no_additive_pull (K : Type*) [Field K] :
    ¬ ∃ l : K × K →+ K, ∀ h, pull (fun p : K × K => p.1 * p.2) 0 id h = l h := by
  rintro ⟨l, hl⟩
  apply mul_failure K
  exact (hl _).trans ((map_add l _ _).trans (congrArg₂ (· + ·) (hl _).symm (hl _).symm))

open TracePairing

/-- Prime-field observables represented by trace pairing, not ordered losses. -/
theorem trace_pull {K : Type*} [Field K] [Finite K] [Algebra (ZMod (ringChar K)) K]
    {k m : ℕ} (f : (Fin k → K) →+ (Fin m → K)) (x : Fin k → K) (y : Fin m → K) :
    pull f x (fun d => form K m d y) = fun h => form K k h (adjoint f y) := by
  funext h
  simpa [pull] using adjoint_spec f h y

/-- The reverse operation on additive maps respects addition of maps. -/
theorem adjoint_add {K : Type*} [Field K] [Finite K] [Algebra (ZMod (ringChar K)) K]
    {k m : ℕ} (f g : (Fin k → K) →+ (Fin m → K)) :
    adjoint (f + g) = adjoint f + adjoint g := by
  apply adjoint_unique
  intro x y
  rw [AddMonoidHom.add_apply, AddMonoidHom.add_apply, map_add, LinearMap.add_apply,
    map_add, adjoint_spec, adjoint_spec]

/-- Test a K-valued linear observable against any scalar via the trace.
The composite is in general only additive when f is additive. -/
theorem field_pull {K : Type*} [Field K] [Finite K] [Algebra (ZMod (ringChar K)) K]
    {k m : ℕ} (f : (Fin k → K) →+ (Fin m → K)) (x h : Fin k → K)
    (l : (Fin m → K) →ₗ[K] K) (a : K) :
    Algebra.trace (ZMod (ringChar K)) K (pull f x l h * a) =
      form K k h (adjoint ((LinearMap.pi (fun _ : Fin 1 => l)).toAddMonoidHom.comp f)
        (fun _ => a)) := by
  rw [← adjoint_spec]
  simp [form, pull]

/-- Exact reverse representatives exist precisely for additive changes at this base.
No linearity of the proposed reverse operation is assumed. -/
theorem represented_iff {K : Type*} [Field K] [Finite K] [Algebra (ZMod (ringChar K)) K]
    {k m : ℕ} (f : (Fin k → K) → (Fin m → K)) (x : Fin k → K) :
    (∃ r : (Fin m → K) → (Fin k → K), ∀ h y,
      form K m (f (x + h) - f x) y = form K k h (r y)) ↔
    ∃ d : (Fin k → K) →+ (Fin m → K), ∀ h, f (x + h) - f x = d h := by
  constructor
  · rintro ⟨r, hr⟩
    refine ⟨⟨⟨fun h => f (x + h) - f x, by simp⟩, ?_⟩, fun _ => rfl⟩
    intro a b
    apply sub_eq_zero.mp
    apply form_separatingLeft m
    intro y
    change form K m ((f (x + (a + b)) - f x) -
      ((f (x + a) - f x) + (f (x + b) - f x))) y = 0
    rw [map_sub, LinearMap.sub_apply, map_add (form K m), LinearMap.add_apply,
      hr, hr, hr, map_add, LinearMap.add_apply, sub_self]
  · rintro ⟨d, hd⟩
    exact ⟨adjoint d, fun h y => by rw [hd, adjoint_spec]⟩

/-- The two-axis obstruction in the actual coordinate spaces of represented_iff. -/
theorem mul_not_represented (K : Type*) [Field K] [Finite K] [Algebra (ZMod (ringChar K)) K] :
    let f : (Fin 2 → K) → (Fin 1 → K) := fun v _ => v 0 * v 1
    ¬ ∃ r : (Fin 1 → K) → (Fin 2 → K), ∀ h y,
      form K 1 (f (0 + h) - f 0) y = form K 2 h (r y) := by
  intro f hr
  obtain ⟨d, hd⟩ := (represented_iff f 0).mp hr
  let a : Fin 2 → K := fun i => if i = 0 then 1 else 0
  let b : Fin 2 → K := fun i => if i = 0 then 0 else 1
  have he := map_add d a b
  rw [← hd, ← hd, ← hd] at he
  simpa [f, a, b] using congrFun he 0

/-- In dual coordinates the transpose Jacobian sends L to L ∘ J.
Only derivatives at the two indicated points are needed. -/
theorem real_transpose {E F : Type*} [NormedAddCommGroup E] [NormedSpace ℝ E]
    [NormedAddCommGroup F] [NormedSpace ℝ F] {f : E → F} {c : F → ℝ} {x : E}
    {J : E →L[ℝ] F} {L : F →L[ℝ] ℝ} (hf : HasFDerivAt f J x)
    (hc : HasFDerivAt c L 0) :
    HasFDerivAt (pull f x c) (L.comp J) 0 := by
  have ht := (hasFDerivAt_id (𝕜 := ℝ) (0 : E)).const_add x
  have hf' : HasFDerivAt f J (x + (0 : E)) := by simpa
  have hd : HasFDerivAt (fun h => f (x + h) - f x) J 0 := by
    simpa [Function.comp_def] using (hf'.comp 0 ht).sub_const (f x)
  exact (show HasFDerivAt c L (f (x + 0) - f x) by simpa).comp 0 hd

end FiniteFields.ReverseCost
