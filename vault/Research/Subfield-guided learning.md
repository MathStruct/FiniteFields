#open-problem #characteristic-2

> **Research note (2026-12-15), asked by the maintainer.** Can a network
> $f(x) = \sigma(Ax + b)$ over the canonical fields $\mathbb{F}_{2^n} \subset \mathbf{On}_2$, with
> $\sigma(x) = 1/\operatorname{reduce}(x)$ (the multiplicative inverse in the smallest subfield
> containing $x$; $\sigma(0) = 0$), be *trained* without gradients, by a rule that replaces
> differentiation with a preference for smaller subfields? Concretely: perturb the parameters
> $A, b$ in parallel and keep the variants whose intermediate values sit "closer" to a target
> subfield, in the orbit sense, until the outputs eventually reduce into it. This is the first
> concrete learner for the repository's declared purpose, the existence question for a *finite
> learning theory*.

> Sources (read): G. Cruttwell, B. Dunfield, M. Lucyshyn-Wilson, *Reverse Derivative Ascent: A
> Categorical Approach to Learning Boolean Circuits*, ACT 2021
> ([arXiv:2101.10488](https://arxiv.org/abs/2101.10488)): learning without descent, but over
> bare Boolean circuits, with no field or subfield structure. B. Fong, D. Spivak, R. Tuyéras,
> *Categorical Foundations of Gradient-Based Learning*, ACT 2021
> ([arXiv:2103.01931](https://arxiv.org/abs/2103.01931)): the gradient-based paradigm whose
> finite analogue is sought. Internal: [[Canonical extension of the nimbers]] (the fields and their
> canonicity), `src/nimfield.jl` (`minimal_degree`, `reduce_field`, `embed`, the orbit oracle
> and the inclusions, already implemented).

## The model

A layer is $\mathbb{F}_2$-affine ($A$ a bit-matrix, $b$ a bit-vector, computable with XOR and the
`CLMul` machinery in the rank encoding) followed by $\sigma = \operatorname{inv} \circ
\operatorname{reduce}$. Two observations fix the identity of the object under study:

1. For a generic element $\operatorname{reduce}(x) = x$, so $\sigma$ is generically **field
   inversion**, and a layer is inversion composed with an affine map. The learner is a deep
   alternation of affine maps with a single canonical pointwise nonlinearity, and *both*
   ingredients are choice-free, with no primitive-polynomial or table choices anywhere, which is
   what makes the question well-posed for this repository in particular.
2. $\sigma$ is $\mathbb{F}_2$-valued-compatible with the whole subfield lattice at once: it
   commutes with every inclusion $\mathbb{F}_{2^d} \subset \mathbb{F}_{2^n}$ ($\sigma$ restricted
   to a subfield is that subfield's own inversion). The map is "lattice-equivariant", and the
   learning question is whether this equivariance can be exploited as a training signal.

## Why ordinary backprop does not apply

No ordered field, hence no loss to decrease; no limits, hence no differential quotient. The
chain-rule-based alternative (Hasse derivatives as an algebraic gradient) is a *separate* research
note, [[Backprop over finite fields]]; the present question deliberately avoids it and asks
whether the **subfield lattice alone** carries enough slope.

## The needle-in-plateau obstruction

The naive fitness, "minimal subfield degree of the intermediate/output values"
(`minimal_degree`), is a step function. For prime $n$ it is *binary*: in $\mathbb{F}_{2^{107}}$
every element has degree $1$ or $107$. A random perturbation of $(A, b)$ moves an intermediate
value to an unrelated degree-$n$ element with probability $1 - 2^{-(n-d)}$, so parallel random
search on this fitness is uniform sampling of needles on a flat plateau. Any viable rule must use
*graded* measures. (This obstruction is the reason the question is about orbits at all.)

## Graded measures: the orbits

Three canonical candidates, in decreasing order of expected usefulness:

1. **Frobenius/Krylov span rank.**
   $\dim_{\mathbb{F}_2} \operatorname{span}\{1, x, x^2, x^4, \dots\}$, computed by iterated
   squaring with early exit: the span climbs one dimension per squaring while $x$ is far from any
   subfield and stalls exactly at $[\mathbb{F}_2(x):\mathbb{F}_2]$. It is the graded
   refinement of `minimal_degree` and the primary fitness. Cost: a few $n$-bit squarings in the
   polynomial basis, at `CLMul` speed.
2. **Multiplicative cosets.** $\mathbb{F}_{2^n}^{\times}$ is cyclic; for $d \mid n$ the subfield
   unit group is the unique subgroup of order $2^d - 1$, and its cosets partition the field. The
   coset index relative to the target subfield is a canonical invariant of "which shell" an
   element is in, and perturbations move across cosets measurably. In the nimber setting the
   discrete logarithm factors through the `NIM16_LOG`/`NIM16_EXP` tables wherever they reach.
3. **Norm and trace coordinates.** $\operatorname{Tr}_{F/E}$, $N_{F/E}$ are always $E$-valued:
   canonical projections onto the target subfield that exist even for elements outside it.

## The search protocol

- **Layerwise greedy, output layer first**: fix the target subfield $E$, choose the last
  layer's parameters so the preimage under $\sigma$ of the target set is hit, recurse backward.
  Each layer has $n(n+1)$ bits of affine freedom, large relative to the per-layer hitting
  probability, which is why layerwise is expected to dominate joint parallel search.
- **Joint variant for comparison**: a $(1+\lambda)$ evolution strategy over the concatenated
  rank-encoded parameters, fitness = sum of span ranks over samples and layers. Fitness
  evaluation is cheap (byte tables + `CLMul` + one inversion per $\sigma$), so large $\lambda$
  is affordable.
- **Termination**: outputs reduce into $E$ via `reduce_field` on the actual data, verified by
  `embed`, not by fitness value.

## Validation protocol

Ground truth is only accessible at small composite degrees where subfields are dense and
enumeration is total: $n = 3, 6, 12, 24$ (and $n = 4, 8$ as trivial power-of-two controls).

1. Enumerate exhaustively what the network *can* express: for small $n$, which maps
   $\mathbb{F}_2^k \to E$ factor through the network with outputs in $E$.
2. Run the search; measure whether span-rank fitness *correlates* with eventual success
   (progress: does the best-fitness lineage reach $E$ more often than uniform sampling?).
3. Compare against the exact algebraic gradient of [[Backprop over finite fields]] (the Hasse
   reverse derivative, computable exactly at these sizes): agreement or disagreement between
   the subfield signal and the derivative signal is a result either way.
4. Baselines: uniform random parameter search; random search with the binary degree fitness
   (expected to fail; confirming the needle-in-plateau analysis is itself a deliverable).

A negative outcome is informative: if the subfield lattice provides no slope, then finite
learning theory needs a different order-theoretic signal than the divisor lattice of $n$.

## Open questions

- Is the span rank informative at prime $n$ at all, beyond the binary degree test? (At $n = 107$
  the Krylov span of any degree-$107$ element is the whole field; only the coset structure
  remains.)
- Expressivity: can layerwise greedy realize *every* map that factors through $E$, or only a
  negligible family? If the latter, characterize it.
- Does the categorical setting of [[Backprop over finite fields]] predict which fitness
  functions are "admissible" (i.e., which arise from a reverse-derivative-like structure)?
