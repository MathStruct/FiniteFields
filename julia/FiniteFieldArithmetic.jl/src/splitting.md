#implementation #construction #characteristic-2 #categorical #comparison

> Subfield splittings (backlog J14): a direct sum $F = E \oplus E^\perp$ of
> $\mathbb{F}_2$-vector spaces for the subfield $E = \mathbb{F}_{2^d}$ of $F = \mathbb{F}_{2^n}$,
> with explicit bases, and on it the transverse gate
> $\sigma_{\text{trans}}(x_E + x_\perp) = x_E + \tilde\sigma(x_\perp)$, which fixes $E$ pointwise
> and lowers the transverse Hamming weight by at least one per step. Prerequisite of R8.

> mathlib: [`Submodule.exists_isCompl`](https://leanprover-community.github.io/mathlib4_docs/Mathlib/LinearAlgebra/Basis/VectorSpace.html#Submodule.exists_isCompl),
> [`Submodule.prodEquivOfIsCompl`](https://leanprover-community.github.io/mathlib4_docs/Mathlib/LinearAlgebra/Projection.html#Submodule.prodEquivOfIsCompl),
> [`Submodule.linearProjOfIsCompl`](https://leanprover-community.github.io/mathlib4_docs/Mathlib/LinearAlgebra/Projection.html#Submodule.linearProjOfIsCompl),
> [`Algebra.trace_algebraMap`](https://leanprover-community.github.io/mathlib4_docs/Mathlib/RingTheory/Trace/Defs.html#Algebra.trace_algebraMap),
> [`FiniteField.roots_X_pow_card_sub_X`](https://leanprover-community.github.io/mathlib4_docs/Mathlib/FieldTheory/Finite/Basic.html#FiniteField.roots_X_pow_card_sub_X).
> Lean: nothing of ours (the Julia code is not formalized).
> Julia: `src/splitting.jl` (`SubfieldSplitting`, `split_subfield`, `splitting_bases`,
> `transverse_coordinates`, `transverse_weight`, `transverse_gate`). tests: `test/splitting.jl`.
> benchmark: `bench/splitting.jl`.
> Literature: R. Lidl, H. Niederreiter, *Finite Fields*, 2nd ed., Cambridge 1997, Thm. 2.3 with
> its proof (the subfields of $\mathbb{F}_{p^n}$ are the $\{x : x^{p^d} = x\}$, $d \mid n$).
> (Cited from memory, not checked against the book in this session; the mathlib declarations
> above are checked.)

## Definitions

$E = \mathbb{F}_{2^d}$, $d \mid n$, is the unique subfield of that order, the kernel of the
Frobenius syndrome $\varphi_d(x) = x^{2^d} + x$ ([[frobenius]]). As a set it does not depend on a
choice of inclusion, so a splitting depends only on $F$ (with its bit basis), $d$ and the
complement $E^\perp$. Every subspace has a complement, but none is canonical in general:

```lean
-- every subspace of a vector space has a complement
#check @Submodule.exists_isCompl
-- Submodule.exists_isCompl (p : Submodule K V) : ∃ q, IsCompl p q
-- and a complement gives V ≃ p × q, (x_p, x_q) ↦ x_p + x_q
#check @Submodule.prodEquivOfIsCompl
-- the trace of an element of the base field: [L : K] • x
#check @Algebra.trace_algebraMap
-- Algebra.trace R S (algebraMap R S x) = finrank R S • x
```

The library offers two complements, `kind = :auto` choosing between them:

| `kind` | $E^\perp$ | when | canonical? |
|---|---|---|---|
| `:trace` | $\ker \mathrm{Tr}_{F/E}$ | $n/d$ odd | yes |
| `:coordinate` | span of the unit vectors $e_i$, $i$ not a pivot of $E$ | always | no: depends on the bit basis of $F$ |

**Trace kernel.** $\mathrm{Tr}_{F/E}$ is $E$-linear and onto, so its kernel has
$\mathbb{F}_2$-dimension $n - d$. On $E$ it is multiplication by $n/d$
(`Algebra.trace_algebraMap`), which in characteristic 2 is the identity for $n/d$ odd and zero for
$n/d$ even. (The construction checks the dimension.) So for $n/d$ odd, $E \cap \ker \mathrm{Tr}_{F/E} = 0$, the sum is direct, and the
$E$-component is the trace itself, $x_E = \mathrm{Tr}_{F/E}(x)$. For $n/d$ even,
$E \subset \ker \mathrm{Tr}_{F/E}$ and there is no complement of this form: `kind = :trace`
throws.

**Coordinate complement.** Write $E$ in reduced row echelon form with the highest set bit of each
basis vector as its pivot; the pivots are exactly the highest set bits of the nonzero elements of
$E$ (the test checks this by enumeration for $n \le 12$). $E^\perp$ is spanned by the unit vectors
at the other $n - d$ positions. Then $x_\perp$ is zero at the pivots, and its transverse
coordinates are the bits of $x$ (after removing $x_E$) at the non-pivot positions.

- **Nimbers** ($n = 2^k$, every $d \mid n$ a power of two): $E$ is the low $d$ bits, so
  $E^\perp$ is the **upper bits**, $x_E = x \bmod 2^d$, and the transverse weight is the popcount
  of $x \gg d$. It vanishes exactly when `level_distance(x, log2(d)) == 0` (tested).
- **$n/d$ even, $n$ not a power of two**, the case without a canonical choice. Example: in the
  rank encoding `nim_field(6)`, $E = \mathbb{F}_8$ has the reduced basis `0x01, 0x1c, 0x28`
  (pivots 0, 4, 5; the same span as the rank basis of $\mathbb{F}_8$ carried in by `DynNim`), so
  $E^\perp = \mathrm{span}(\texttt{0x02}, \texttt{0x04}, \texttt{0x08})$ (pinned by a test). Another
  bit basis of $\mathbb{F}_{64}$ (`conway_field(6)`) gives a different complement.

The coordinate rule also applies when $n/d$ is odd (`kind = :coordinate` explicitly); R8 compares
the two.

## The transverse gate

With transverse coordinates $c \in \mathbb{F}_2^{m}$, $m = n - d$, in the basis
$b_1, \dots, b_m$ of $E^\perp$ (`splitting_bases`):

$$
\sigma_{\text{trans}}\Bigl(x_E + \sum_i c_i b_i\Bigr) = x_E + \sum_i \tilde\sigma(c)_i\, b_i,
\qquad \tilde\sigma(c)_i = c_i c_{i+1}, \quad c_{m+1} = 0,
$$

in code `c & (c >> 1)`; any other map on the coordinates can be passed as `transverse_gate(S, x, g)`.

- **It fixes $E$ pointwise and keeps the $E$-component:** $c = 0$ gives $\tilde\sigma(c) = 0$.
- **It contracts:** $w_H(\tilde\sigma(c))$ counts the adjacent pairs $c_i = c_{i+1} = 1$, which is
  at most $w_H(c) - 1$ for $c \ne 0$ (each run of ones loses its last one). So from transverse
  weight $w$ the orbit reaches $x_E$ after at most $w$ steps. This holds everywhere, not only
  near $E$ (tested on every element for $n \le 12$).
- **It is quadratic over $\mathbb{F}_2$:** a linear map, then degree-2 coordinate functions, then a
  linear map. The tests check that every third derivative
  $D_a D_b D_c\, \sigma_{\text{trans}}$ vanishes and that a second derivative does not, so the
  algebraic degree is exactly 2 when $m \ge 2$. J15 will compute it directly.
- **It is not injective.** A vector of weight 1 goes to 0, as 0 does. The same holds for every
  map that lowers the weight of each nonzero vector.

**This choice of $\tilde\sigma$ is ours.** The backlog asks for "a Hamming-weight-contractive
quadratic map on $E^\perp$" without fixing one. $c_i c_{i+1}$ is the simplest map we found with
all three properties; its coordinates depend on the chosen basis of $E^\perp$, so for
`:coordinate` it is a map on bit positions, and for `:trace` on the coordinates of the reduced
basis of $\ker \mathrm{Tr}_{F/E}$. There the transverse weight is at most the Hamming weight of
the bits of $x_\perp$, not equal to it. Whether a different $\tilde\sigma$ suits the learners
better is a question for R8.

The contrast with inversion ("unlike inversion" in the backlog), that $x \mapsto x^{-1}$ does not
keep elements near $E$ near $E$, is not claimed here. R7 and R8 measure it.

## API

| function | result |
|---|---|
| `SubfieldSplitting(F, d; kind = :auto)` | the splitting; cold, allocates |
| `splitting_bases(S)` | `(basis of E, basis of E⊥)`, `Vector{F}` each, increasing pivots |
| `split_subfield(S, x)` | `(x_E, x_⊥)` |
| `transverse_coordinates(S, x)` | $c$, packed into `storagetype(F)` |
| `transverse_weight(S, x)` | $w_H(c)$, an `Int` |
| `transverse_gate(S, x)`, `transverse_gate(S, x, g)` | $\sigma_{\text{trans}}(x)$ with $\tilde\sigma$ or `g` |

Every static representation is covered: nimbers, rank-encoded `nim_field`, Conway and
pseudo-Conway fields, AES, GHASH. **`DynNim` is not**: no caller needs it yet.

## Algorithms

All maps are $\mathbb{F}_2$-linear except $\tilde\sigma$, so construction is linear algebra on
`UInt128` bit rows:

1. **$E$** is the kernel of the map with images $\varphi_d(e_i)$ on the unit vectors. It has
   dimension $d$ (checked at construction) and is reduced to echelon form.
2. **$E^\perp$** is either the kernel of $x \mapsto \mathrm{Tr}_{F/E}(x)$, computed with
   `frobenius(x, d i)`, or the non-pivot unit vectors.
3. **The coordinates of the unit vectors** in the combined basis $(E, E^\perp)$, by inverting the
   $n \times n$ matrix (Gauss–Jordan). The last $n - d$ coordinates give a byte table
   `coord` ($x \mapsto c$), and the basis of $E^\perp$ a byte table `lift`
   ($c \mapsto \sum c_i b_i$), both by the existing `byte_tables` and `apply_bytes`.

Application uses table lookups only:

- `split_subfield` costs two lookups: $x_\perp = \mathrm{lift}(\mathrm{coord}(x))$ and
  $x_E = x + x_\perp$.
- `transverse_gate` also costs two, because the lift is linear:
  $\sigma_{\text{trans}}(x) = x + \mathrm{lift}(c \oplus \tilde\sigma(c))$.

Both are `@stable`. The JET block of `test/jet.jl` covers eight fields.

## What the tests check

`test/splitting.jl` (1,410,070 tests) checks the following for every $d \mid n$ and every kind
that applies. The fields are the nimber levels up to 128 bits, `nim_field(n)` for
$n \in \{3, 5, 6, 10, 12, 24, 30, 127\}$, `conway_field(n)` for
$n \in \{4, 6, 8, 12, 15, 20, 64\}$, two pseudo-Conway fields, AES and GHASH. The checks use
every element for $n \le 12$ and random elements otherwise.

- **The bases:** together they are a basis of $F$, and the $E$-basis lies in
  $\{x : x^{2^d} = x\}$ (by repeated squaring, independent of the code).
  - For `:coordinate`: the $E^\perp$-basis consists of unit vectors at the non-pivots. For
    $n \le 12$ the pivots are compared with the top bits of all nonzero elements of $E$.
  - For `:trace`: the trace of the $E^\perp$-basis is zero, with the trace computed by squaring.
- **The split:** $x_E + x_\perp = x$, $x_E \in E$, the split is idempotent on both components and
  additive, and $x_E = \mathrm{Tr}_{F/E}(x)$ for `:trace`.
- **The transverse coordinates:** they fit in $n - d$ bits, lift back to $x_\perp$, and their
  weight is zero exactly on $E$; for `:coordinate` it equals the weight of $x_\perp$.
- **The gate:**
  - it keeps $x_E$ and its coordinates are `c & (c >> 1)`;
  - the weight drops by at least one per step, and $w$ steps reach $x_E$;
  - it fixes $E$, and `g = identity`, `zero`, `~` behave as expected;
  - its third derivatives vanish and one second derivative does not.
- **Nimbers:** the bases are the low and the upper unit vectors, the split masks the bits, and the
  weight vanishes exactly where `level_distance` does.
- **Other checks:**
  - elements of $E$ obtained through `embed`, and the rank basis of $\mathbb{F}_{2^d}$ carried in
    by `DynNim`, split as $(e, 0)$;
  - the pinned example $\mathbb{F}_8 \subset$ `nim_field(6)` above;
  - argument errors: $d \nmid n$, $d = 0$, `:trace` with $n/d$ even, an unknown kind;
  - the trivial case $E = F$.

Not checked: that no "better" complement exists for $n/d$ even (a question without a definition
yet), and anything about learning, which is R8's subject.

## Categorical view

A splitting is a biproduct decomposition in $\mathbf{Vect}_{\mathbb{F}_2}$:

- the inclusions $\iota_E : E \to F$ and $\iota_\perp : E^\perp \to F$;
- the projections $\pi_E, \pi_\perp$, with $\pi_E \iota_E = 1$, $\pi_\perp \iota_\perp = 1$,
  $\pi_E \iota_\perp = 0$, $\pi_\perp \iota_E = 0$ and $\iota_E\pi_E + \iota_\perp\pi_\perp = 1_F$.

This is `Submodule.prodEquivOfIsCompl`, and the identities are what the split tests check.

$\iota_E$ is a ring map, so it is natural to ask whether the complement is also an $E$-subspace
(closed under multiplication by $E$) and whether the Galois group preserves it. Tested in the last
testset of `test/splitting.jl`:

| complement | $E \cdot E^\perp \subset E^\perp$ | $\sigma^d(E^\perp) = E^\perp$ | tested on |
|---|---|---|---|
| trace kernel | yes | yes, also $\sigma$ | six pairs, `nim_field` and Conway, $n/d \in \{3, 5\}$ |
| nimber upper bits | yes | no | GF16 ⊃ GF4, GF256 ⊃ GF16, GF4; GF2_64 ⊃ GF2_16 |
| coordinate, outside the nimbers | no | no | `nim_field(6)` and `conway_field(6)` ⊃ $\mathbb{F}_8$, `nim_field(12)` ⊃ $\mathbb{F}_8$, `conway_field(15)` ⊃ $\mathbb{F}_{32}$ |

The trace kernel is the kernel of an $E$-linear map that commutes with the Galois group, so both
answers are yes in general, not only on the tested pairs. The other two rows hold only for the
tested pairs. Read categorically, for $n/d$ odd the splitting is one of $E$-vector spaces with a
Galois action. The nimber upper bits are a splitting of $E$-vector spaces only. A coordinate
complement is in general only an $\mathbb{F}_2$-splitting: that is what "not canonical" means
here.

The gate $\sigma_{\text{trans}} = \iota_E\pi_E + \iota_\perp\tilde\sigma\pi_\perp$ is a morphism
of sets, not of vector spaces, which is the point of a nonlinearity.

## Contrast with $\mathbb{R} \subset \mathbb{C}$

$\mathbb{C} = \mathbb{R} \oplus i\mathbb{R}$ has a canonical complement, the orthogonal one for the
standard inner product, which is also the trace kernel: $\mathrm{Tr}_{\mathbb{C}/\mathbb{R}}(z) = 2
\operatorname{Re} z$. That works because $[\mathbb{C} : \mathbb{R}] = 2$ is invertible in
$\mathbb{R}$.

Over $\mathbb{F}_2$ the degree $n/d$ is invertible exactly when it is odd. That is the `:trace`
case, where $x_E = \mathrm{Tr}_{F/E}(x)$ plays the role of
$\operatorname{Re} z = \tfrac12 \mathrm{Tr}(z)$. For $n/d$ even, as for
$\mathbb{F}_4 \subset \mathbb{F}_{16}$, the analogue of "$\operatorname{Re}$" does not exist.

There is also no ordering or absolute value in which "near $E$" could mean small $|x_\perp|$
([[frobenius]], *Contrast*). The transverse weight is a Hamming weight in a chosen basis, a
combinatorial substitute.

## Measurements

`bench/splitting.jl`, ns per element over 4096 elements (throughput), build time of the splitting
in µs:

Julia 1.13.1, `emeraldrapids` (the cloud container, 2026-12-17):

| F, d | kind | `x * x` | `inv` | split | weight | gate | build (µs) |
|---|---|---|---|---|---|---|---|
| GF256, 4 | coordinate | 0.4 | 0.4 | 0.4 | 0.2 | 0.6 | 1.5 |
| nim_field(6), 2 | trace | 0.6 | 0.6 | 0.3 | 0.3 | 0.5 | 1.8 |
| nim_field(6), 3 | coordinate | 0.8 | 0.6 | 0.3 | 0.3 | 0.5 | 0.9 |
| nim_field(12), 4 | trace | 3.1 | 2.8 | 2.8 | 0.5 | 3.2 | 2.6 |
| conway_field(12), 3 | coordinate | 0.6 | 0.5 | 3.6 | 0.4 | 2.8 | 2.3 |
| GF2_64, 8 | coordinate | 16.4 | 43.8 | 9.5 | 1.7 | 5.7 | 31.6 |
| GF2_128, 16 | coordinate | 37.0 | 109.3 | 28.6 | 10.3 | 28.6 | 125.4 |
| GF2_128_GHASH, 64 | coordinate | 9.1 | 333.5 | 29.7 | 8.1 | 28.4 | 151.9 |

Read-off:

- **At 64 and 128 bits,** the gate costs 0.35 times (GF2_64) and 0.77 times (GF2_128) a
  multiplication. It costs 4 to 12 times less than an inversion. GHASH is the exception: its
  carry-less multiplication is fast, so the gate costs 3 times a multiplication there.
- **Below 16 bits,** every operation takes under 4 ns. The differences between them are too small
  to interpret from one run: for example, the same split operation took 0.3 ns at 6 bits and
  2.8 ns at 12 bits.
- **Building a splitting** takes 1 to 3 µs up to 12 bits and 125 to 150 µs at 128 bits. The
  construction is not optimised or profiled. That is why a splitting is built once and kept.
