#open-problem #categorical #characteristic-2

> **Research note (2026-12-15, revised the same day), asked by the maintainer.** Gradient-based
> learning has a categorical form: parametrised maps, reverse derivatives and lenses. Which parts
> transfer to functions over $\mathbb{F}_{2^n}$? Answer of the revision: the differential
> *category* structure exists over any commutative ring, but on **polynomial syntax**, not on
> functions; on functions over $\mathbb{F}_{2^n}$ one gets a Cartesian *difference* category whose
> linear maps are exactly the $\mathbb{F}_2$-linear maps. What genuinely needs $\mathbb{R}$ is the
> descent step. The first draft's claims that differential-category axioms fail over finite
> fields, that $\mathbb{F}_2[x^2]$ is additive and that mixed Hasse partials need not commute were
> wrong; they are corrected below.

> mathlib: [`Polynomial.hasseDeriv`](https://leanprover-community.github.io/mathlib4_docs/Mathlib/Algebra/Polynomial/HasseDeriv.html#Polynomial.hasseDeriv),
> [`Polynomial.hasseDeriv_comp`](https://leanprover-community.github.io/mathlib4_docs/Mathlib/Algebra/Polynomial/HasseDeriv.html#Polynomial.hasseDeriv_comp),
> [`Polynomial.taylor_coeff`](https://leanprover-community.github.io/mathlib4_docs/Mathlib/Algebra/Polynomial/Taylor.html#Polynomial.taylor_coeff),
> [`MvPolynomial.pderiv_comm`](https://leanprover-community.github.io/mathlib4_docs/Mathlib/Algebra/MvPolynomial/PDeriv.html#MvPolynomial.pderiv_comm)
> (checked in the source at our tag `v4.36.0`). No multivariate Hasse derivatives in mathlib
> (code search, 2026-12-15).
> Literature (read, numbers checked in the arXiv PDFs):
> B. Fong, D. Spivak, R. Tuyéras, *Backprop as Functor*, LICS 2019
> ([arXiv:1711.10455](https://arxiv.org/abs/1711.10455)), Theorem III.2: gradient descent and
> backprop as a functor $\mathbf{Para} \to \mathbf{Learn}$ over Euclidean spaces.
> R. Cockett, G. Cruttwell, J. Gallagher, J.-S. P. Lemay, B. MacAdam, G. Plotkin, D. Pronk,
> *Reverse derivative categories* ([arXiv:1910.07065](https://arxiv.org/abs/1910.07065)),
> Example 5.2 ($\mathrm{POLY}_R$ is a Cartesian differential category for every commutative rig
> $R$), Example 14.1 (and a reverse differential category).
> M. Alvarez-Picallo, J.-S. P. Lemay, *Cartesian Difference Categories*, LMCS 17(3) 2021
> ([arXiv:2011.12600](https://arxiv.org/abs/2011.12600)), Proposition 5.3: abelian groups with
> arbitrary functions and $\partial[f](x, y) = f(x + y) - f(x)$ form a Cartesian difference
> category, not a differential one; its linear maps are the group homomorphisms.
> P. Wilson, F. Zanasi, *Reverse Derivative Ascent*, EPTCS 333 (2021)
> ([arXiv:2101.10488](https://arxiv.org/abs/2101.10488)), Definition 17, Proposition 21,
> remark after Definition 22: over Boolean functions the reverse derivative is defined only on
> "safe" circuits, and does not make Boolean circuits a reverse derivative category.
> G. S. H. Cruttwell, B. Gavranović, N. Ghani, P. Wilson, F. Zanasi, *Categorical Foundations of
> Gradient-Based Learning* ([arXiv:2103.01931](https://arxiv.org/abs/2103.01931)),
> Examples 2.9, 3.2, 3.5, 3.13, 4.4: the lens framework instantiated at $\mathrm{POLY}_{\mathbb{Z}_2}$.
> (The first draft attributed the parametric-lens framework to Fong–Spivak–Tuyéras and gave wrong
> authors for the other three arXiv papers; corrected from the arXiv records.)
> Checks: `research/finite_learning/checks.py` (items 3, 4, 5).

## Four ingredients of the Euclidean framework

They fail independently, so they are kept apart:

1. a Cartesian category of maps closed under composition;
2. a differential that is linear in the tangent (Cartesian differential category axioms);
3. a dagger on the linear maps (an inner product), turning the forward into a reverse
   derivative (Cockett et al., abstract: a reverse derivative is a forward derivative plus a
   dagger on the linear maps);
4. order and completeness of $\mathbb{R}$, turning a gradient into a descent step.

## Ingredients 1–3 over a finite field: they exist, on syntax

- **Polynomials as syntax.** $\mathrm{POLY}_{\mathbb{F}_{2^n}}$ (objects $k \in \mathbb{N}$, maps
  tuples of polynomials, formal partial derivatives) is a Cartesian differential and a reverse
  differential category (Cockett et al., Examples 5.2 and 14.1, for every commutative rig). The
  chain rule, linearity in the tangent and symmetry of mixed partials hold there; mathlib has
  the last as `MvPolynomial.pderiv_comm` for any commutative semiring. CGGWZ run their whole
  framework on $\mathrm{POLY}_{\mathbb{Z}_2}$ (Examples 2.9, 3.2). So, at the level of syntax, the
  backprop functor transfers to finite fields: this is published, not a hypothesis.
- **Exact Taylor.** For a polynomial $f$, $f(x + y) = \sum_k (D^{(k)} f)(x)\, y^k$ with Hasse
  derivatives $D^{(k)}$, no limits (`Polynomial.taylor_coeff`, univariate).
- **The dagger.** The trace pairing $(a, b) \mapsto \operatorname{Tr}_{\mathbb{F}_{2^n}/\mathbb{F}_2}(ab)$
  is nondegenerate and symmetric, so every $\mathbb{F}_2$-linear map has an adjoint.

## The real obstruction: syntax is not semantics

Over a finite field $\mathbb{F}_q$, $x^q$ and $x$ are the same function but have formal
derivatives $q x^{q-1} = 0$ and $1$. The formal derivative is not a function of the function.
Consequences:

1. **Inversion has derivative zero.** As a polynomial function, $x^{-1} = x^{q - 2}$, and
   $q - 2$ is even, so $\frac{d}{dx} x^{q-2} = 0$ formally (checks, item 5), while the
   rational-function derivative $-x^{-2} = x^{-2}$ is nonzero. A backprop over the learner of
   [[Subfield-guided learning]] built from reduced polynomials sees **no signal through its only
   nonlinearity**. Choosing another representative (degree $\ge q$) changes the derivative: the
   choice is the whole content.
2. **$\mathbb{F}_2$-linear layers are nearly invisible.** An $\mathbb{F}_2$-linear map of
   $\mathbb{F}_{2^n}$ is a linearized polynomial $L(x) = \sum_{i < n} a_i x^{2^i}$, and
   $L'(x) = a_0$: the formal derivative sees only the $\mathbb{F}_{2^n}$-linear part of a bit
   matrix.
3. **Boolean precedent.** Wilson–Zanasi meet the same problem over $\mathbb{Z}_2$ ($x^2 = x$):
   their reverse derivative is defined only on "safe" circuits (Definition 17, Proposition 21),
   and they note it does not make Boolean circuits a reverse derivative category (remark after
   Definition 22).

On **functions** the natural structure is the difference $\partial[f](x, y) = f(x + y) - f(x)$.
Functions between finite-dimensional $\mathbb{F}_{2^n}$-spaces form a full subcategory of the
category of abelian groups and arbitrary maps, closed under products, so they form a **Cartesian
difference category** by Alvarez-Picallo–Lemay, Proposition 5.3 (proved in Lean:
[[Functions over a finite field form a Cartesian difference category]]). Its linear maps are the group
homomorphisms, i.e. the **$\mathbb{F}_2$-linear maps**: precisely the bit-matrix layers of the
learner, with the trace pairing as their dagger. The difference is not additive in $y$ in
general: for $x^3$, $\partial = x^2 y + x y^2 + y^3$ is not (checks, item 4). (The first draft
used $x^2$ as its example; its difference $y^2$ *is* additive over any field of characteristic
2.)

## Corrections to the first draft

- "Additivity in the base point fails": not an axiom of either structure, and it fails over
  $\mathbb{R}$ as well ($\partial_x (x y^2) = y^2$). Removed.
- "First Hasse derivatives land in $\mathbb{F}_2[x^2]$, which are additive": the first part is
  right (in characteristic 2 only odd exponents survive differentiation), the second is wrong.
  The additive polynomials are the linearized ones $\sum a_i x^{2^i}$; $x^6 \in \mathbb{F}_2[x^2]$
  is not additive (checks, item 3).
- "Mixed second Hasse derivatives can differ in characteristic 2": wrong; mixed partials commute
  over any commutative semiring (`MvPolynomial.pderiv_comm`; for Hasse derivatives,
  $D^{(1,0)} D^{(0,1)} = D^{(1,1)} = D^{(0,1)} D^{(1,0)}$). What fails in characteristic 2 is
  *iterating* in one variable: $D^{(1)} \circ D^{(1)} = 2 D^{(2)} = 0$ (`Polynomial.hasseDeriv_comp`
  with $k = l = 1$).

## Ingredient 4: descent

There is no order, so no "decrease the loss". The existing replacement is reverse derivative
*ascent* (Wilson–Zanasi; CGGWZ Example 3.13): over $\mathbb{Z}_2$ the update $p \mapsto p + p'$
flips the parameter bits the reverse derivative points at. Whether that is a learner with
guarantees is open; the known lower bounds for gradient-style methods on parities (see
[[Learning as decoding]]) suggest that over finite fields an algebraic learner is the right
comparison.

## Open questions

- Is there a *reverse* difference category (a dagger on the linear maps of a Cartesian difference
  category), and is functions-over-$\mathbb{F}_{2^n}$ with the trace pairing an instance? Not
  found in the two papers above; search before defining.
- Which canonical representative of a function (reduced polynomial, safe circuit, ...) gives a
  derivative that is useful for learning, given that the reduced representative kills inversion?
- Lean (R6, done 2026-12-15): the Cartesian difference structure on functions
  $\mathbb{F}_q^k \to \mathbb{F}_q^m$ and the trace pairing as a dagger on its linear maps are
  proved, see [[Functions over a finite field form a Cartesian difference category]]. mathlib has
  no Cartesian differential or difference categories; `google-deepmind/formal-papers-2020` has a
  formalization of Alvarez-Picallo–Lemay (not used; see that note).
