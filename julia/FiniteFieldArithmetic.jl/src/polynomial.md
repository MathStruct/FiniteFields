#implementation #algorithm #characteristic-2 #categorical #comparison

> Dense univariate polynomials $F[X]$ over a binary field $F$ (backlog J16): `FieldPoly{F}` with
> degree, evaluation, division with remainder, a monic `gcd` and the extended Euclidean algorithm.
> A general library feature, needed to canonicalise a rational hypothesis $P/Q$ in R9 by dividing
> out $\gcd(P, Q)$.

> mathlib: [`EuclideanDomain.div_add_mod`](https://leanprover-community.github.io/mathlib4_docs/Mathlib/Algebra/EuclideanDomain/Defs.html#EuclideanDomain.div_add_mod),
> [`Polynomial.degree_mod_lt`](https://leanprover-community.github.io/mathlib4_docs/Mathlib/Algebra/Polynomial/FieldDivision.html#Polynomial.degree_mod_lt),
> [`Polynomial.instEuclideanDomain`](https://leanprover-community.github.io/mathlib4_docs/Mathlib/Algebra/Polynomial/FieldDivision.html#Polynomial.instEuclideanDomain),
> [`EuclideanDomain.gcd_eq_gcd_ab`](https://leanprover-community.github.io/mathlib4_docs/Mathlib/Algebra/EuclideanDomain/Basic.html#EuclideanDomain.gcd_eq_gcd_ab),
> [`EuclideanDomain.dvd_gcd`](https://leanprover-community.github.io/mathlib4_docs/Mathlib/Algebra/EuclideanDomain/Basic.html#EuclideanDomain.dvd_gcd),
> [`Polynomial.monic_normalize`](https://leanprover-community.github.io/mathlib4_docs/Mathlib/Algebra/Polynomial/FieldDivision.html#Polynomial.monic_normalize),
> [`span_gcd`](https://leanprover-community.github.io/mathlib4_docs/Mathlib/RingTheory/PrincipalIdealDomain.html#span_gcd),
> [`Polynomial.eval_eq_sum_range`](https://leanprover-community.github.io/mathlib4_docs/Mathlib/Algebra/Polynomial/Eval/Degree.html#Polynomial.eval_eq_sum_range),
> [`Polynomial.funext`](https://leanprover-community.github.io/mathlib4_docs/Mathlib/Algebra/Polynomial/Roots.html#Polynomial.funext),
> [`FiniteField.roots_X_pow_card_sub_X`](https://leanprover-community.github.io/mathlib4_docs/Mathlib/FieldTheory/Finite/Basic.html#FiniteField.roots_X_pow_card_sub_X).
> Lean: nothing of ours (the Julia code is not formalized).
> Julia: `src/polynomial.jl` (`FieldPoly`, `coefficients`, `leading_coefficient`, `monic`, and
> methods of `degree`, `divrem`, `div`, `rem`, `gcd`, `gcdx`, `powermod`, `^`, evaluation `p(x)`).
> tests: `test/polynomial.jl`. benchmark: `bench/polynomial.jl`.
> Literature: none cited with a theorem number; the facts used are mathlib's declarations above.
> The degree bounds of the extended Euclidean algorithm are backed only by the tests.

## Definitions

$F[X]$ for a field $F$ is a Euclidean domain with the degree as Euclidean function: for $b \ne 0$
there are unique $q, r$ with $a = qb + r$ and $\deg r < \deg b$.

```lean
#check @EuclideanDomain.div_add_mod   -- b * (a / b) + a % b = a
#check @Polynomial.degree_mod_lt      -- q ≠ 0 → (p % q).degree < q.degree
```

The **gcd** is the monic generator of the ideal $(a, b)$, and $0$ for $a = b = 0$. It divides $a$
and $b$, every common divisor divides it, and Bézout holds:

```lean
#check @EuclideanDomain.dvd_gcd       -- c ∣ a → c ∣ b → c ∣ gcd a b
#check @EuclideanDomain.gcd_eq_gcd_ab -- gcd a b = a * gcdA a b + b * gcdB a b
#check @span_gcd                      -- span {gcd x y} = span {x, y}
#check @Polynomial.monic_normalize    -- p ≠ 0 → Monic (normalize p)
```

mathlib's `gcd` on `K[X]` comes from the `NormalizedGCDMonoid`, so it is `normalize`d, which is
monic. `gcd` here makes the same choice. `gcdx(a, b)` returns $(g, s, t)$ with $g = sa + tb$, $g$
monic, and $(0, 1, 0)$ for $a = b = 0$ (as Julia's `gcdx(0, 0)`).

## Categorical view

Divisibility is a preorder on $F[X]$; up to units (on the monic polynomials and $0$) it is a
partial order, the **divisibility lattice**, with $1$ at the bottom and $0$ at the top. In this
poset, viewed as a thin category, $\gcd(a, b)$ is the **product** of $a$ and $b$ (the meet:
`dvd_gcd` is its universal property) and $\operatorname{lcm}$ the coproduct. Through
$a \mapsto (a)$ the lattice is order-reversing isomorphic to the lattice of ideals of the PID
$F[X]$, where the meet becomes the sum $(a) + (b) = (\gcd(a, b))$ (`span_gcd`). The Euclidean
algorithm computes this sum from generators. R9's canonical form of a rational function, $P/Q$
with $\gcd(P, Q) = 1$ and $Q$ monic, picks one representative of each element of the fraction
field $F(X)$.

## Contrast with $\mathbb{R}$ and $\mathbb{C}$

Over an infinite field a polynomial is determined by its values (`Polynomial.funext`, which needs
`[Infinite R]`). Over $F = \mathbb{F}_{q}$ it is not: $X^q - X$ vanishes on all of $F$, its roots
are exactly the elements of $F$ (`FiniteField.roots_X_pow_card_sub_X`), so polynomial functions
$F \to F$ are the polynomials modulo $X^q - X$, of degree $< q$. A `FieldPoly` is a formal
polynomial, not a function: `FieldPoly` values compare coefficientwise, and two that agree on every
element of `F` may differ (tested: $X^{2^n} - X$ vanishes on every element for $n \le 8$). The
Euclidean structure itself (division, gcd, Bézout) is the same as over $\mathbb{R}$ or
$\mathbb{C}$; in characteristic 2 subtraction is addition, and squaring is additive,
$(a + b)^2 = a^2 + b^2$ (tested).

## Design

- **Representation.** `FieldPoly{F}` holds a `Vector{F}`, lowest degree first, trimmed: no
  trailing zeros, so the zero polynomial is the empty vector and the representation is unique
  (`==` and `hash` compare coefficients). Dense, because R9's polynomials have small degree.
  Restricted to `F <: BinaryFieldElement`; `DynNim` is not covered.
- **Degree** of the zero polynomial is `-1` (an `Int`, so `degree` is type-stable), the
  convention `algebraic_degree` (J15) already uses. mathlib has `degree 0 = ⊥` and
  `natDegree 0 = 0`. `degree(p)` is a method of the package's `degree`, which on a field type
  means $[F : \mathbb{F}_2]$; dispatch on the argument keeps the two apart.
- **Immutable in use.** Every operation returns a new polynomial; nothing exposes the buffer
  (`coefficients` copies). Internally the gcd reduces two buffers in place (`fp_rem!`), so a gcd
  allocates two coefficient vectors and, for large rows, one reusable table.
- **Division** multiplies by the inverse of the divisor's leading coefficient once, and skips that
  when the divisor is monic. `DivideError` for a zero divisor.
- **Evaluation** is Horner's rule. `p(x)` with `x` in a field where `F * typeof(x)` is defined
  (for nimbers, any level containing `F`) evaluates in the larger field; tested with a `GF16`
  polynomial at a `GF256` point.
- **Printing**: highest degree first, every coefficient in hexadecimal as elements print, e.g.
  `FieldPoly{GF256}(0x01*x^2 + 0x53*x + 0xca)`. Coefficients equal to one are printed too
  (`0x01*x`), so a coefficient never reads as an integer.
- **`powermod(p, k, m)`** takes `k::BigInt` as well, for $X^{2^n} \bmod f$ in Rabin's test.

## The private gcds

The package already had two polynomial gcds, both local closures. J16 replaces neither (backlog);
the tests check that `FieldPoly` agrees with both where they overlap:

- `polyfield.jl`, `is_irreducible_poly` (Rabin's test over $\mathbb{F}_2$, polynomials as
  `BigInt` bit patterns). The test writes Rabin's test with `FieldPoly{GF2}` and `powermod` and
  compares it with `is_irreducible_poly` on all $2^n$ polynomials $x^n + \dots$ for $n \le 9$
  (1,022 cases). **Could it be expressed through `FieldPoly`?** Not without a cost:
  `FieldPoly{GF2}` stores one byte per coefficient and does a scalar product per coefficient pair,
  where the bit pattern does a shift and XOR per coefficient. It would need a packed
  $\mathbb{F}_2[X]$ specialisation (a `FieldPoly{GF2}` backed by bit words). Rabin's test runs once
  per `poly_field` call, so there is no pressure to change it.
- `nimber_fast.jl`, `find_root` (Cantor–Zassenhaus over a nimber field at table-build time). Its
  `pmod`, `pdiv`, `pgcd`, `monic`, `padd` and `psqmod` are exactly `rem`, `div`, `gcd`, `monic`,
  `+` and a squaring modulo $g$. The test checks that the modulus $f$ of `GF2_16` and `GF2_32`
  splits into distinct linear factors, $\gcd(f, X^{2^n} - X) = f$, and that the root `find_root`
  returns is a root of $f$. **Could it be expressed through `FieldPoly`?** Yes, apart from one
  point: `find_root` multiplies with `mul(MulTable(), ...)` explicitly, because it runs while the
  `CLMul` tables of the field it serves are being built, and `FieldPoly` uses `*`, which is the
  default strategy (`CLMul` for `GF2_64` and `GF2_128`). Rewriting it needs either a strategy
  parameter on the `FieldPoly` operations or a check that the default strategy does not depend on
  the tables under construction. Not done.

## Measurements

`bench/polynomial.jl`, Julia 1.13.1, Intel Emerald Rapids (the cloud container), BenchmarkTools
minimum times, random polynomials of exact degree $d$ (almost always coprime, so the gcd runs the
whole Euclidean algorithm). `divrem` divides a degree-$2d$ polynomial by a degree-$d$ one.

| field | $d$ | `a * b` (µs) | `divrem` (µs) | `gcd` (µs) | `gcd` / $d^2$ (ns) | `gcdx` (µs) |
|---|---|---|---|---|---|---|
| `GF2` | 8 | 0.03 | 0.06 | 0.10 | 1.5 | 0.79 |
| `GF2` | 128 | 3.6 | 2.6 | 3.1 | 0.19 | — |
| `GF256` | 8 | 0.06 | 0.09 | 0.12 | 1.8 | 1.1 |
| `GF256` | 32 | 0.42 | 0.45 | 0.64 | 0.63 | 4.7 |
| `GF256` | 128 | 6.8 | 5.8 | 9.1 | 0.56 | — |
| `GF2_16` | 32 | 1.4 | 1.3 | 2.1 | 2.1 | 8.5 |
| `GF2_16` | 128 | 23 | 24 | 28 | 1.7 | — |
| `GF2_64` | 32 | 22 | 25 | 22 | 22 | 64 |
| `GF2_64` | 128 | 291 | 305 | 301 | 18 | — |
| `GF2_128` | 32 | 43 | 43 | 50 | 49 | 138 |
| `GF2_128` | 128 | 657 | 654 | 674 | 41 | — |
| `nim_field(12)` | 128 | 52 | 60 | 54 | 3.3 | — |
| `conway_field(13)` | 128 | 12 | 9.2 | 13 | 0.77 | — |

All three operations do about $d^2$ coefficient products and are bound by the scalar `*`: a
separate measurement (a loop of `s += a * x` over 129 elements) gave 1.2 ns per product for
`GF256`, 2.8 ns for `GF2_16`, 19 ns for `GF2_64` and 40 ns for `GF2_128`, which matches the
`gcd / d²` column. `gcdx` is 4–8 times slower than `gcd` at $d = 32$ because it builds the cofactors
with full polynomial products (it allocates per step).

### J16b — Reusing multiplication tables

Each nonzero coefficient scales a row of the longer factor. In long division each
nonzero quotient coefficient scales the divisor except its leading term, which
cancels directly. For rows of at least 192 products in `GF2_64` or 384 in `GF2_128`,
`fp_addrow!` rebuilds the byte tables used by `MulBy` in one scratch matrix per
product, division or gcd. Euclid switches back to scalar multiplication as the
divisor shrinks. All other fields retain scalar multiplication.

Run `julia --project=bench bench/polynomial_large.jl` from the package directory
at 534a8ad (copy the script there) and with J16b. Julia 1.13.1 on znver4,
minimum times in µs, scalar → selected method. Products and gcd use two random
degree-`d` inputs. Division uses degrees `2d` and `d`.

| Field | d | Product | divrem | gcd |
|---|---:|---:|---:|---:|
| GF2_64 | 128 | 324 → 325 | 326 → 321 | 333 → 329 |
| GF2_64 | 192 | 737 → 454 | 730 → 458 | 742 → 744 |
| GF2_64 | 1024 | 20914 → 4091 | 20699 → 4119 | 20766 → 6150 |
| GF2_128 | 256 | 2463 → 2432 | 2455 → 2418 | 2476 → 2450 |
| GF2_128 | 384 | 5538 → 4957 | 5509 → 4968 | 5539 → 5494 |
| GF2_128 | 1024 | 39313 → 18990 | 39089 → 19171 | 39030 → 25923 |

These conservative cutoffs give measurable product and division savings on this CPU.
At degree 1024 product allocations grew from 16520 to 32992 bytes and from
32904 to 98528 bytes respectively. In 16 profiled product/division pairs,
`fp_addrow!` recorded 70 and 269 samples on table construction and 53 and 265
on the lookup loop header respectively. Sampling counts vary between runs.

## Not done, proposals

- A packed `FieldPoly{GF2}` (bit words), which would let `is_irreducible_poly` use `FieldPoly`.
- Subquadratic algorithms (Karatsuba, half-gcd): not needed at R9's degrees.
- `DynNim` coefficients.
