#open-problem #categorical #characteristic-2

> **Research note (2026-12-15), asked by the maintainer.** Fong, Spivak and Tuyéras build gradient-based
> learning as parametric lenses over the category **Smooth** of finite-dimensional Euclidean
> spaces and smooth maps. The maintainer's hypothesis: this essentially requires $\mathbb{R}$ or
> $\mathbb{C}$ arithmetic and is not realizable over countable fields. Question: which parts of
> the framework survive over the finite fields $\mathbb{F}_{2^n}$, with **Hasse derivatives** as
> the differential structure? Working hypothesis to test: the *backprop functor* is
> field-agnostic, and what genuinely requires $\mathbb{R}$ is only the *descent step* of
> gradient descent, the order, the limits, the monotone decrease, so over $\mathbb{F}_{2^n}$ the
> learning semantics must be replaced by something else. Candidate replacement: search in the
> subfield lattice, [[Subfield-guided learning]].

> Sources (read): B. Fong, D. Spivak, R. Tuyéras, *Categorical Foundations of Gradient-Based
> Learning*, ACT 2021 ([arXiv:2103.01931](https://arxiv.org/abs/2103.01931)). J. Cockett,
> G. Cruttwell, M. Lucyshyn-Wilson, *Reverse derivative categories*, CT2019
> ([arXiv:1910.07065](https://arxiv.org/abs/1910.07065)): the categorical reverse mode, no
> analysis required. G. Cruttwell, B. Dunfield, M. Lucyshyn-Wilson, *Reverse Derivative Ascent:
> A Categorical Approach to Learning Boolean Circuits*, ACT 2021
> ([arXiv:2101.10488](https://arxiv.org/abs/2101.10488)): the closest existing "finite learning
> theory": least-change search driven by the reverse derivative, over bare Boolean circuits.
> G. Cruttwell, M. Lucyshyn-Wilson, *Cartesian Difference Categories*
> ([arXiv:2011.12600](https://arxiv.org/abs/2011.12600)): the structure obtained when the
> differential is *not* linear in the tangent argument. Internal: [[Canonical extension of the
> nimbers]]; mathlib status of Hasse derivatives for `ZMod`/`MvPolynomial` not yet checked
> (search before defining anything).

## What the Euclidean framework needs

Four ingredients, which must be separated because they fail independently:

1. a Cartesian monoidal category of "smooth" maps, closed under the chain rule;
2. a *linear-in-the-tangent* differential $\mathrm{D}[f]\langle x, -\rangle$ (the Jacobian),
   with the Cartesian differential category axioms;
3. an inner product, to transpose the Jacobian into a gradient (the adjoint);
4. the order and completeness of $\mathbb{R}$, to turn the gradient into a *descent direction*
   and define learning as iterative monotone decrease.

## What survives over $\mathbb{F}_{2^n}$, verbatim

- Every function $\mathbb{F}_{2^n}^k \to \mathbb{F}_{2^n}^m$ is polynomial (univariate degree at
  most $2^n - 1$; in the canonical representation it is *some* polynomial, no choices needed).
  The Hasse derivatives obey the Leibniz rule and the chain rule, and Taylor is *exact* without
  any limit:
  $\mathrm{D}(f)(x; y) = f(x + y) - f(x) = \sum_{|\alpha| > 0} \mathrm{D}^\alpha f(x)\, y^\alpha$.
  In this one respect the finite setting is *better* than $\mathbb{R}$: the difference quotient
  is an identity, not a limit.
- The **trace pairing** $(a, b) \mapsto \operatorname{Tr}_{\mathbb{F}_{2^n}/\mathbb{F}_2}(ab)$ is
  a nondegenerate symmetric bilinear form. It gives adjoints of $\mathbb{F}_2$-linear maps, hence
  an algebraic gradient: for $f$ with linear part $L(x)$, the element $g$ with
  $\operatorname{Tr}(g y) = \mathrm{D}[f]\langle x, y\rangle_{\text{linear}}$ for all $y$. The
  reverse derivative (composition of adjoints along the network) is then available in the sense
  of ([arXiv:1910.07065](https://arxiv.org/abs/1910.07065)), which deliberately uses no analysis
  at all.

So ingredients (1, partially), (2, weakened) and (3) have finite analogues. The backprop *functor*
on a parametric category should therefore transfer: reverse-mode AD is a purely equational
consequence of the chain rule and adjoints.

## What breaks: the precise content of "requires $\mathbb{R}$"

1. **Smoothness is vacuous.** "Smooth map" selects nothing over a finite field; every map is
   polynomial. If the analogue of **Smooth** is taken to be all functions, the framework cannot
   distinguish simple from complex. The finite analogue of "smoothness" must be a *restriction*
   (low Hasse degree, bounded Krylov structure, subfield-factorable, …); this is the same
   degree-control move that analysis over finite fields always makes, and it is the repository's
   whole **Analysis** program in miniature.
2. **The differential is not linear in the tangent.** The higher-order terms
   $\mathrm{D}^\alpha f(x)\, y^\alpha$, $|\alpha| > 1$, cannot be divided away: no limits, and
   $p \mid \binom{p}{k}$ kills the classical first-order formula. Over $\mathbb{F}_2$:
   $\mathrm{D}(x^2)(x; y) = 2xy + y^2 = y^2$, which is quadratic in $y$. So the Cartesian
   differential category axiom (linearity of $\mathrm{D}[f]\langle x, -\rangle$) fails.
3. **Additivity in the base point fails too.** For $f = x y^3$ over $\mathbb{F}_2$:
   $\partial f/\partial x = y^3$, and $(u + v)^3 = u^3 + u^2v + uv^2 + v^3 \ne u^3 + v^3$ in
   characteristic 2. (Univariate first Hasse derivatives happen to land in
   $\mathbb{F}_2[x^2]$, the Frobenius polynomials, which *are* additive, so the failure needs
   $\ge 2$ variables, which is worth stating correctly.)
4. **No descent.** There is no order, so no notion of "decreasing the loss"; the algebraic
   gradient does not select a direction. Optimization over $\mathbb{F}_2$ is constraint
   satisfaction. This is the ingredient that genuinely needs $\mathbb{R}$, and its replacement
   is the open problem.

So the maintainer's hypothesis is refined, not refuted: **Smooth needs $\mathbb{R}$, the backprop
functor does not.** The countable-field objection lands exactly on the differential *category*
axioms (points 2 and 3) and the descent semantics (point 4), not on reverse AD itself.

## Candidate categorical homes

- **Cartesian difference categories** ([arXiv:2011.12600](https://arxiv.org/abs/2011.12600)):
  keep the *full* difference $\mathrm{D}[f]\langle x, y\rangle$, drop linearity in $y$. The
  Hasse/Kähler difference over characteristic $p$ is the expected instance for our fields; check
  whether $\mathbb{F}_{2^n}$ appears among their examples or must be constructed (a small,
  self-contained theorem candidate for `lean/`).
- **Reverse derivative categories** ([arXiv:1910.07065](https://arxiv.org/abs/1910.07065)): the
  functorial reverse AD, available as soon as a (difference-)derivative structure and a pairing
  exist.
- **Reverse derivative ascent** ([arXiv:2101.10488](https://arxiv.org/abs/2101.10488)): the
  existing learning rule in this tradition, least-change search over Boolean circuits. Research
  question specific to this repository: does RDA over the *canonical fields*, with
  $\sigma = \operatorname{inv} \circ \operatorname{reduce}$ as the nonlinearity, learn anything that
  RDA over bare $\mathbb{F}_2^n$ vectors cannot? The subfield lattice, the rank encoding and
  the Frobenius orbit structure are exactly what the Boolean setting lacks, so this is where a
  *finite learning theory* would have to show its surplus value.

## Worked target

1. Implement Hasse-mode reverse AD over $\mathbb{F}_{2^3}$, $\mathbb{F}_{2^6}$,
   $\mathbb{F}_{2^{12}}$ (polynomial/ANF representation; degrees explode, so these sizes only).
   Deliverable: the exact algebraic gradient of the loss for the learner of
   [[Subfield-guided learning]].
2. Compare, on that learner: does the subfield-closeness fitness agree with the algebraic
   gradient signal? Agreement validates the lattice as a "slope"; disagreement localizes what
   the categorical framework sees that the lattice does not.
3. Check mathlib for Hasse derivatives (`MvPolynomial`, `ZMod`) before defining anything;
   formalize the chain rule instance only if absent.
4. Negative results are deliverables: if RDA over fields shows no surplus over RDA over
   Booleans on these instances, that bounds the finite learning theory from above and refines
   the question.

## Open questions

- Is there a notion of "loss" other than subfield depth whose optimization is well-defined
  *without* an order (e.g. coset-index lexicographic minimization, which is order-free but
  still total)?
- Does the FST parametric-lens construction transfer verbatim to
  $\mathbf{Para}(\mathrm{Poly}_{\mathbb{F}_{2^n}})$ with the trace-pairing adjoint, or does the
  vacuity of smoothness break a step of the functor? Which restriction of polynomials restores
  a non-vacuous **Smooth$_{2^n}$**?
- Second derivatives: Hasse second derivatives are *not* symmetric in characteristic 2
  ($\partial^2/\partial x \partial y$ vs $\partial^2/\partial y \partial x$ can differ, unlike
  over $\mathbb{R}$). The FST framework's tangent structure relies on symmetry. Where exactly
  does that surface in the lens formalism?
- The observation that univariate first Hasse derivatives are exactly Frobenius-linear
  ($\partial \mathbb{F}_2[x]/\partial x \subseteq \mathbb{F}_2[x^2]$): is the "linear part" of a
  network therefore always a Frobenius-twisted linear map, and does that constrain what a
  finite "gradient" can ever see?
