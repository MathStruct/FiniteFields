#implementation #algorithm #characteristic-2 #categorical

> Trace and norm (backlog J12): `field_trace(E, x)` and `field_norm(E, x)` for
> $E = \mathbb{F}_{2^d} \subset F = \mathbb{F}_{2^n}$, returned as an element of `E`, for every
> representation (`Nimber`, `Nim`, `PolyElement`, `DynNim`); without `E` the absolute ones
> ($E = \mathbb{F}_2$). The trace is one byte-table map, the norm an Itoh–Tsujii-shaped addition
> chain.

> mathlib: [`Algebra.trace`](https://leanprover-community.github.io/mathlib4_docs/Mathlib/RingTheory/Trace/Defs.html#Algebra.trace),
> [`Algebra.norm`](https://leanprover-community.github.io/mathlib4_docs/Mathlib/RingTheory/Norm/Defs.html#Algebra.norm);
> for finite fields [`FiniteField.algebraMap_trace_eq_sum_pow`](https://leanprover-community.github.io/mathlib4_docs/Mathlib/FieldTheory/Finite/Trace.html#FiniteField.algebraMap_trace_eq_sum_pow),
> [`FiniteField.algebraMap_norm_eq_prod_pow`](https://leanprover-community.github.io/mathlib4_docs/Mathlib/FieldTheory/Finite/Trace.html#FiniteField.algebraMap_norm_eq_prod_pow),
> [`FiniteField.algebraMap_norm_eq_pow`](https://leanprover-community.github.io/mathlib4_docs/Mathlib/FieldTheory/Finite/GaloisField.html#FiniteField.algebraMap_norm_eq_pow),
> [`FiniteField.norm_surjective`](https://leanprover-community.github.io/mathlib4_docs/Mathlib/FieldTheory/Finite/GaloisField.html#FiniteField.norm_surjective),
> [`Algebra.trace_surjective`](https://leanprover-community.github.io/mathlib4_docs/Mathlib/RingTheory/Trace/Basic.html#Algebra.trace_surjective),
> [`Algebra.trace_trace`](https://leanprover-community.github.io/mathlib4_docs/Mathlib/RingTheory/Trace/Defs.html#Algebra.trace_trace),
> [`Algebra.norm_norm`](https://leanprover-community.github.io/mathlib4_docs/Mathlib/RingTheory/Norm/Transitivity.html#Algebra.norm_norm),
> [`Algebra.trace_algebraMap`](https://leanprover-community.github.io/mathlib4_docs/Mathlib/RingTheory/Trace/Defs.html#Algebra.trace_algebraMap),
> [`Algebra.norm_algebraMap`](https://leanprover-community.github.io/mathlib4_docs/Mathlib/RingTheory/Norm/Defs.html#Algebra.norm_algebraMap),
> [`Algebra.traceForm_nondegenerate`](https://leanprover-community.github.io/mathlib4_docs/Mathlib/RingTheory/Trace/Basic.html#Algebra.traceForm_nondegenerate).
> Lean: nothing of ours (the Julia code is not formalized).
> Julia: `src/traceform.jl` (`field_trace`, `field_norm`). tests: `test/trace.jl`. benchmark:
> `bench/traceform.jl`.
> Literature: R. Lidl, H. Niederreiter, *Finite Fields*, 2nd ed., Cambridge 1997, §2.3:
> Def. 2.22 (trace), Thm. 2.23 (its properties), Thm. 2.24 (every linear functional is
> $x \mapsto \mathrm{Tr}(\beta x)$), Thm. 2.26 (transitivity), Def. 2.27 (norm), Thm. 2.28 (its
> properties), Thm. 2.29 (transitivity). (Numbers cited from memory, not checked against the
> book in this session.)

## Definitions

For $E = \mathbb{F}_{q}$, $q = 2^d$, and $F = \mathbb{F}_{2^n}$, $k = n/d$:

$$
\mathrm{Tr}_{F/E}(x) = \sum_{i<k} x^{q^i}, \qquad
N_{F/E}(x) = \prod_{i<k} x^{q^i} = x^{(q^k - 1)/(q - 1)} = x^{(2^n - 1)/(2^d - 1)}.
$$

Both are invariant under $x \mapsto x^q$, so they land in $E$. mathlib defines them as the trace
and determinant of multiplication by $x$ as an $E$-linear map, and proves the formulas above for
finite fields:

```lean
theorem FiniteField.algebraMap_trace_eq_sum_pow :
    algebraMap K L (Algebra.trace K L x) =
      ∑ i ∈ Finset.range (Module.finrank K L), x ^ (Nat.card K ^ i)

theorem FiniteField.algebraMap_norm_eq_prod_pow :
    algebraMap K L (Algebra.norm K x) =
      ∏ i ∈ Finset.range (Module.finrank K L), x ^ (Nat.card K ^ i)
```

## API

| call | result |
|---|---|
| `field_trace(x)`, `field_norm(x)` | `GF2`, for every `BinaryFieldElement` |
| `field_trace(E, x)`, `field_norm(E, x)` | `E`, when `embed(typeof(x), ::E)` is a standard inclusion, or `E` is `GF2` or `typeof(x)` |
| `field_trace(x::DynNim, d = 1)`, `field_norm(x::DynNim, d = 1)` | `DynNim` of degree `d`, `d` dividing `nim_degree(x)` |

The value comes back in `E`, not in `F`: the result is read through the existing inclusions
(`embed`, `embed_degree`), so `embed(F, field_trace(E, x))` is the sum of conjugates in `F`.
Pairs without a standard inclusion throw the `ArgumentError` of `embed`: a subfield
$\mathbb{F}_{16} \subset$ `GF256_AES` exists, but there are 4 inclusions of `GF16` into it and none is
preferred (`polyfield.md`); the absolute trace and norm need no inclusion and work for AES and
GHASH too.

The names are `field_trace` and `field_norm`, not `tr` and `norm`, so that they do not clash with
`LinearAlgebra.tr` and `LinearAlgebra.norm` (matrix trace, vector norm) for code that loads both.
This is a choice made in J12, not by the maintainer.

## Algorithms

- **Absolute trace.** $\mathrm{Tr}_{F/\mathbb{F}_2}$ is $\mathbb{F}_2$-linear, so
  $\mathrm{Tr}(x) = \langle \tau, x \rangle$ with $\tau_i = \mathrm{Tr}(e_i)$ for the basis $e_i$
  of the representation: one `count_ones(bits(x) & τ)`, parity. $\tau$ is built at compile time
  per field (`@generated`) by the definition.
- **Relative trace.** $\mathbb{F}_2$-linear $F \to E$: a byte-table map (`byte_tables`,
  `apply_bytes`) whose columns are $\mathrm{Tr}_{F/E}(e_i)$ read in $E$, built at compile time.
  "Read in $E$" is a linear left inverse of the inclusion, from the reduced row echelon form of
  the columns $\iota(e_j^E)$ (`restriction_images`); the same construction as the projections of
  `DynNim` (`dynnim.jl`, `build_pair`).
- **Absolute norm.** $x^{2^n - 1}$, which is $1$ for $x \ne 0$: `GF2(!iszero(x))`.
- **Relative norm.** With $\gamma_j = \prod_{i<j} x^{q^i}$:
  $\gamma_{2j} = \gamma_j^{q^j}\gamma_j$ and $\gamma_{j+1} = \gamma_j^q\,x$, along the binary
  expansion of $k$ from the top; the Frobenius powers $y \mapsto y^{q^j}$ are the byte tables of
  `frobenius_table` (`inversion.jl`), constants of the generated code. Cost about
  $2\log_2 k$ products and table maps instead of $k - 1$ products and $n - d$ squarings. The
  result is restricted to $E$ by the left inverse above (for nimber levels: truncation, since
  they are nested as integers). This is Itoh–Tsujii's chain with $2$ replaced by $q$; for $d = 1$
  it is the chain of $a^{2^n - 1}$, whose last squaring Itoh–Tsujii skips.
- **DynNim.** The same formulas on the runtime type: $n - d$ Frobenius maps (`frobenius`, one
  linear map each) for the trace, the chain above for the norm, and the projection
  `pair_map(·, 3, d, L)` of `reduce_degree` to read the result in degree $d$. No per-pair tables.

## What the tests check

`test/trace.jl`, against the definitions computed by squaring in $F$ (independent of the code
above), for every pair of nimber levels, `nim_field(d) ⊂ nim_field(n)` for
$n \in \{3, 6, 10, 12, 24, 30, 36, 127\}$, Conway pairs for $n \in \{4, 6, 8, 12, 15, 20, 64\}$, and
`DynNim` for $L \in \{1, 2, 6, 12, 24, 30, 64, 128\}$, every $d \mid n$:

- the value lies in $E$ and equals the definition (exhaustively for $n \le 12$, 200 or 60 random
  elements above);
- $\mathrm{Tr}$ additive, $N$ multiplicative (Thm. 2.23 (i), 2.28 (ii));
- $\mathrm{Tr}(1) = k \bmod 2$, $N(1) = 1$, $\mathrm{Tr}(a) = ka$ and $N(a) = a^k$ for
  $a \in E$ (Thm. 2.23 (iii), 2.28 (iii); mathlib `Algebra.trace_algebraMap`,
  `Algebra.norm_algebraMap`);
- surjectivity: the traces of a basis of $F$ have rank $d$; the norm hits all of $E$
  (exhaustively for $n \le 12$);
- transitivity $\mathrm{Tr}_{E/K} \circ \mathrm{Tr}_{F/E} = \mathrm{Tr}_{F/K}$ and
  $N_{E/K} \circ N_{F/E} = N_{F/K}$ in nine towers (Thm. 2.26, 2.29);
- agreement across representations: Conway fields and `nim_field` through `embed`, nimber
  subfields of `nim_field(12)`, `DynNim` against `nim_field`;
- the absolute trace and norm of AES and GHASH, and the errors for $d \nmid n$ and for subfields
  without a standard inclusion.

JET's `@test_opt` covers both functions for each kind of pair (`test/jet.jl`), and the static
methods are under DispatchDoctor's `@stable`.

## Categorical view

The finite subfields of $\mathbf{On}_2$ (equivalently of $\overline{\mathbb{F}}_2$) form a poset
under inclusion, isomorphic to the positive integers (admissible degrees, for `DynNim`) under
divisibility. Transitivity and $\mathrm{Tr}_{F/F} = \mathrm{id}$ say that
$F \mapsto F$, $(E \subset F) \mapsto \mathrm{Tr}_{F/E}$ is a functor from the opposite of that
poset to abelian groups ($\mathbb{F}_2$-vector spaces), and $N$ a functor to commutative monoids
(to abelian groups on $F^\times$). Inclusion goes the other way, covariantly; the composite
$E \hookrightarrow F \xrightarrow{\mathrm{Tr}} E$ is multiplication by $k$, which is $0$ when $k$
is even: in characteristic 2 the trace is not a retraction of the inclusion as it is (up to the
factor $1/k$) in characteristic 0. The norm composite is $a \mapsto a^k$, a bijection of $E$
exactly when $\gcd(k, 2^d - 1) = 1$.

The trace form $(x, y) \mapsto \mathrm{Tr}_{F/E}(xy)$ is nondegenerate (mathlib
`Algebra.traceForm_nondegenerate`, separable extensions), so $\beta \mapsto \mathrm{Tr}(\beta\,\cdot)$
is an isomorphism $F \cong \mathrm{Hom}_E(F, E)$ of $E$-vector spaces (Thm. 2.24).

## Contrast with $\mathbb{R} \subset \mathbb{C}$

For $\mathbb{C}/\mathbb{R}$: $\mathrm{Tr}(z) = 2\,\mathrm{Re}\,z$ and $N(z) = |z|^2$, a positive
definite quadratic form that is the square of the absolute value. For a quadratic extension
$F/E$ in characteristic 2 ($k = 2$): $N_{F/E}$ is still a quadratic form over $E$ that vanishes
only at $0$ (a product of conjugates), but $E$ has no ordering, so "positive" has no meaning and
$N$ is not the square of an absolute value compatible with the field operations (the only one on
a finite field is trivial: every $x \ne 0$ has $x^m = 1$ for some $m \ge 1$, so $|x|^m = 1$ and
$|x| = 1$). $\mathrm{Tr}_{F/E}$ is still $E$-linear and onto, but kills $E$
itself ($\mathrm{Tr}(a) = 2a = 0$), where $2\,\mathrm{Re}$ is injective on $\mathbb{R}$.

## Measurements

`bench/traceform.jl`, one run, Julia 1.13.1, x86_64-linux (CPU reported as `emeraldrapids`),
2026-12-17. Nanoseconds per element, throughput (`field_trace.(E, a)` over 4096 random nonzero
elements, through a function barrier). "naive" is the definition: $k - 1$ Frobenius powers by
squaring, added or multiplied. `x * y` and `inv` are the field's defaults, for scale.

| $E \subset F$ | trace | naive Tr | norm | naive N | `x * y` | `inv` |
|---|---|---|---|---|---|---|
| GF2 ⊂ GF256 | 0.0 | 12.7 | 0.0 | 13.2 | 0.6 | 0.4 |
| GF16 ⊂ GF256 | 0.3 | 6.2 | 0.5 | 6.4 | 0.6 | 0.4 |
| GF2 ⊂ GF2_16 | 0.1 | 61.3 | 0.1 | 98.4 | 2.0 | 1.0 |
| GF16 ⊂ GF2_16 | 0.5 | 36.4 | 5.6 | 44.6 | 2.0 | 1.0 |
| GF2 ⊂ GF2_64 | 0.1 | 1586 | 0.1 | 3243 | 25.4 | 61.0 |
| GF16 ⊂ GF2_64 | 2.7 | 1496 | 134 | 1893 | 25.4 | 61.0 |
| GF256 ⊂ GF2_64 | 2.7 | 1395 | 99.9 | 1701 | 25.4 | 61.0 |
| GF2 ⊂ GF2_128 | 0.4 | 7626 | 0.5 | 14930 | 57.6 | 159 |
| GF16 ⊂ GF2_128 | 12.1 | 8250 | 450 | 9984 | 57.6 | 159 |
| GF2_64 ⊂ GF2_128 | 12.0 | 4349 | 78.5 | 4408 | 57.6 | 159 |
| GF2 ⊂ nim_field(12) | 0.1 | 90.2 | 0.0 | 132 | 4.2 | 3.2 |
| GF16 ⊂ nim_field(12) | 0.5 | 61.8 | 13.4 | 71.3 | 4.2 | 3.2 |
| nim_field(3) ⊂ nim_field(12) | 0.5 | 70.1 | 13.6 | 85.0 | 4.2 | 3.2 |
| conway_field(2) ⊂ conway_field(64) | 2.7 | 407 | 53.3 | 470 | 3.5 | 115 |
| conway_field(8) ⊂ conway_field(64) | 2.7 | 352 | 28.2 | 419 | 3.5 | 115 |
| GF2 ⊂ GF2_128_GHASH | 0.6 | 1693 | 0.5 | 4507 | 11.1 | 482 |

(The GHASH row was labelled `conway_field(128)` by the script of that run; the label is fixed
since. "0.0" is below 0.05 ns: the absolute trace and norm vectorise.)

Reading:

- The trace is one table map: 0.1–12 ns, 25–700 times the definition. The absolute trace (a
  masked parity) is the cheapest operation of the package.
- The relative norm costs about $\lceil\log_2 k\rceil$ to $2\log_2 k$ products, 3–30 times faster
  than the definition. For nimbers it is slower than `inv` when $k$ is large (GF16 ⊂ GF2_128,
  $k = 32$: 450 ns against 159 ns), because the nimber `inv` uses the norm recursion of the
  tower (`nimber.jl`), where each quadratic norm $N(a_1 X + a_0) = a_1^2 \cdot F/2 + a_0 a_1 +
  a_0^2$ costs products one level down. The same recursion would give $N_{F/E}$ for nimber
  levels as a composite of quadratic norms; not done (open, see the Backlog).
- An earlier run passed `E` as a plain `DataType` value in the global loop and measured about
  3 µs per element for everything: dynamic dispatch per element of the broadcast. Calls with a
  constant or type-parameter `E` (any compiled caller) do not have it; `@test_opt` checks that.
