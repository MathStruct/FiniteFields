#theorem #categorical #characteristic-2 #comparison

> **Theorem.** Abelian groups and *arbitrary* functions, with $\varepsilon = \mathrm{id}$ and the
> difference combinator $\partial[f](x, y) = f(x + y) - f(x)$, form a Cartesian difference
> category whose linear maps are the group homomorphisms (Alvarez-Picallo–Lemay, Proposition 5.3).
> In particular all functions $\mathbb{F}_q^k \to \mathbb{F}_q^m$ do, with the
> $\mathbb{F}_p$-linear maps as linear maps; for a finite field the trace pairing
> $\langle x, y\rangle = \sum_i \operatorname{Tr}_{\mathbb{F}_q/\mathbb{F}_p}(x_i y_i)$ gives every
> linear map a unique adjoint, and $f \mapsto f^\dagger$ is a dagger on them. All of it is proved
> in Lean (R6).

> Literature: M. Alvarez-Picallo, J.-S. P. Lemay, *Cartesian Difference Categories*, LMCS 17(3)
> 2021 ([arXiv:2011.12600](https://arxiv.org/abs/2011.12600)): Section 2.1 (Cartesian left additive
> categories), Section 4.1 (infinitesimal extensions, axioms [E.1]–[E.3]), Section 4.2 (Cartesian
> difference categories, axioms [C∂.0]–[C∂.7]), Section 5.2, Proposition 5.3 (abelian groups and
> functions) and the paragraph after it (linear maps = homomorphisms). The axioms were checked
> against the arXiv LaTeX source.
> mathlib: [`FiniteField.trace_to_zmod_nondegenerate`](https://leanprover-community.github.io/mathlib4_docs/Mathlib/FieldTheory/Finite/Trace.html#FiniteField.trace_to_zmod_nondegenerate),
> [`LinearMap.BilinForm.toDual`](https://leanprover-community.github.io/mathlib4_docs/Mathlib/LinearAlgebra/BilinearForm/Properties.html#LinearMap.BilinForm.toDual),
> [`AddMonoidHom.toZModLinearMap`](https://leanprover-community.github.io/mathlib4_docs/Mathlib/Algebra/Module/ZMod.html#AddMonoidHom.toZModLinearMap).
> mathlib has no Cartesian left additive, differential or difference categories (searched
> 2026-12-15, also CombinatorialGames). Another library does: `google-deepmind/formal-papers-2020`,
> directory `arxiv/2011.12600` (found by GitHub code search; not read, outside this session's
> repository scope; not a dependency, see *Open*).
> Lean (complete, no `sorry`, only the standard axioms): `lean/FiniteFields/DifferenceCategory.lean`.
> Internal: [[Backprop over finite fields]] (why differences and not derivatives).

## The definitions

A **Cartesian left additive category** has commutative monoids as hom-sets, precomposition
preserving sums and zero, and chosen binary products with additive projections. A **Cartesian
difference category** adds an infinitesimal extension $\varepsilon$ (a monoid morphism on each
hom-set with $\varepsilon(g \circ f) = \varepsilon(g) \circ f$, compatible with the projections)
and a difference combinator $\partial[f] : A \times A \to B$ for each $f : A \to B$ with eight
axioms. In elementwise form (generalized elements $x, y, z$):

| axiom | statement |
|---|---|
| [C∂.0] | $f(x + \varepsilon y) = f(x) + \varepsilon\,\partial[f](x, y)$ |
| [C∂.1] | $\partial[f + g] = \partial[f] + \partial[g]$, $\partial[0] = 0$, $\partial[\varepsilon f] = \varepsilon\,\partial[f]$ |
| [C∂.2] | $\partial[f](x, y + z) = \partial[f](x, y) + \partial[f](x + \varepsilon y, z)$, $\partial[f](x, 0) = 0$ |
| [C∂.3] | $\partial[\mathrm{id}] = \pi_1$, $\partial[\pi_0] = \pi_0 \pi_1$, $\partial[\pi_1] = \pi_1 \pi_1$ |
| [C∂.4] | $\partial[\langle f, g\rangle] = \langle \partial[f], \partial[g]\rangle$ |
| [C∂.5] | $\partial[g \circ f] = \partial[g] \circ \langle f \pi_0, \partial[f]\rangle$ (chain rule) |
| [C∂.6] | $\partial\partial[f]((x, y), (0, z)) = \partial[f](x + \varepsilon y, z)$ |
| [C∂.7] | $\partial\partial[f]((x, y), (z, 0)) = \partial\partial[f]((x, z), (y, 0))$ |

A map is **linear** if $\partial[f] = f \circ \pi_1$ (Section 4.5). Compared with a Cartesian
*differential* category, [C∂.2] replaces additivity in the tangent $y$ by a cocycle rule, and
[C∂.0] is an exact first-order Taylor formula. Every Cartesian differential category is a
Cartesian difference category with $\varepsilon = 0$, and conversely the objects with
$\varepsilon(1_A) = 0$ of a Cartesian difference category form a Cartesian differential category
(Section 4.3, the two propositions there).

In Lean the classes take the products as data and are written with `≫` (`f ≫ g` is the paper's
$g \circ f$); the terminal object of the paper is omitted (no axiom uses it):

```lean
class CartesianDifferenceCategory (C : Type u) [Category.{v} C] [∀ X Y : C, AddCommMonoid (X ⟶ Y)]
    extends CartesianLeftAdditiveCategory C where
  ε : ∀ {X Y : C}, (X ⟶ Y) → (X ⟶ Y)
  d : ∀ {A B : C}, (A ⟶ B) → (prod A A ⟶ B)
  ax0 : ∀ {X A B : C} (f : A ⟶ B) (x y : X ⟶ A), (x + ε y) ≫ f = x ≫ f + ε (lift x y ≫ d f)
  ax5 : ∀ {A B D : C} (f : A ⟶ B) (g : B ⟶ D), d (f ≫ g) = lift (fst ≫ f) (d f) ≫ d g
  -- … ε_add, ε_zero, ε_comp, ε_fst, ε_snd, ax1_add … ax7 (all eight axioms)
```

## The instance and the linear maps

`AbBar` (objects: a type with `AddCommGroup`; morphisms: all functions) with `ε := id` and
`d f := fun p => f (p.1 + p.2) - f p.1` is an instance; each axiom is a one-line computation in an
abelian group (for [C∂.7]: both sides equal $f(x + y + z) - f(x + z) - f(x + y) + f(x)$).

```lean
instance : CartesianDifferenceCategory AbBar        -- Proposition 5.3
theorem AbBar.isLinear_iff {A B : AbBar} (f : A ⟶ B) :
    IsLinear f ↔ ∃ φ : A →+ B, ⇑φ = ap f
```

For a finite field $K$ of characteristic $p$, the objects `AbBar.ofPi K k` $= K^k$ span a full
subcategory closed under products (closure not formalized), so it is a Cartesian difference
category too, and its linear maps are the additive maps, i.e. the $\mathbb{F}_p$-linear maps
(`AddMonoidHom.toZModLinearMap`). Over $\mathbb{F}_{2^n}$ these are exactly the bit-matrix
layers of [[Subfield-guided learning]].

## The trace pairing as a dagger

$\langle x, y\rangle_k = \sum_{i<k} \operatorname{Tr}_{K/\mathbb{F}_p}(x_i y_i)$ is symmetric and
$\mathbb{F}_p$-bilinear, and nondegenerate because the trace form of $K$ is
(`trace_to_zmod_nondegenerate`, applied to one coordinate). Hence:

```lean
theorem TracePairing.exists_unique_adjoint {k m : ℕ} (f : (Fin k → K) →+ (Fin m → K)) :
    ∃! g : (Fin m → K) →+ (Fin k → K), ∀ x y, form K m (f x) y = form K k x (g y)
theorem TracePairing.adjoint_adjoint (f) : adjoint (adjoint f) = f
theorem TracePairing.adjoint_comp (f g) : adjoint (g.comp f) = (adjoint f).comp (adjoint g)
theorem TracePairing.adjoint_id : adjoint (AddMonoidHom.id (Fin k → K)) = AddMonoidHom.id _
```

So the linear maps of the difference category of functions over $K$ carry a dagger. This is
ingredient 3 of [[Backprop over finite fields]] ("a dagger on the linear maps"), now on functions
rather than on polynomial syntax.

## Contrast with $\mathbb{R}$

Over $\mathbb{R}$ the smooth maps form a Cartesian *differential* category, the derivative is
linear in the tangent, and the dagger on linear maps comes from the inner product. Over a finite
field the derivative of syntax is not a function of the function (see [[Backprop over finite fields]]),
the difference is a function of the function but only satisfies the cocycle rule [C∂.2] in the
tangent, and the dagger exists only on the $\mathbb{F}_p$-linear maps, from the trace pairing,
which has no positivity (it has isotropic vectors, e.g. $x = (1, 1)$ in $\mathbb{F}_2^2$). Not done
here: whether these data form a *reverse* difference category; no definition was found in
Alvarez-Picallo–Lemay to test against.

## Open

- Use `google-deepmind/formal-papers-2020` (`arxiv/2011.12600`) instead of the local definitions?
  The repository policy prefers existing libraries; it was found but not read (outside this
  session's repository scope) and would be a new dependency with its own toolchain pin:
  maintainer's decision.
- A reverse difference structure (dagger + difference), and whether the trace pairing gives one.
- The closure of `ofPi` under products as a categorical statement (an equivalence
  $K^k \times K^m \cong K^{k+m}$), and the full subcategory as a Lean object.
