#implementation #algorithm #characteristic-2 #categorical #comparison

> The algebraic normal form (backlog J15): every function $f : \mathbb{F}_2^n \to \mathbb{F}_2^m$
> is a unique polynomial in the input bits with every exponent at most 1, and the largest monomial
> degree in it is its algebraic degree over $\mathbb{F}_2$. Here it is computed by the in-place
> Möbius transform over all $2^n$ inputs, on functions of $\mathbb{F}_{2^n}$ read through the bit
> encoding. Exhaustive, so a diagnostic for $n \le 20$, not a hot path. Prerequisite of R8.

> mathlib: [`MvPolynomial.R`](https://leanprover-community.github.io/mathlib4_docs/Mathlib/FieldTheory/Finite/Polynomial.html#MvPolynomial.R),
> [`MvPolynomial.range_evalᵢ`](https://leanprover-community.github.io/mathlib4_docs/Mathlib/FieldTheory/Finite/Polynomial.html#MvPolynomial.range_evalᵢ),
> [`MvPolynomial.ker_evalₗ`](https://leanprover-community.github.io/mathlib4_docs/Mathlib/FieldTheory/Finite/Polynomial.html#MvPolynomial.ker_evalₗ),
> [`IncidenceAlgebra.moebius_inversion_bot`](https://leanprover-community.github.io/mathlib4_docs/Mathlib/Combinatorics/Enumerative/IncidenceAlgebra.html#IncidenceAlgebra.moebius_inversion_bot).
> Lean: nothing of ours (the Julia code is not formalized).
> Julia: `src/anf.jl` (`anf!`, `anf`, `algebraic_degrees`, `algebraic_degree`).
> tests: `test/anf.jl`. benchmark: `bench/anf.jl`.
> Literature: none cited with a theorem number. The degree of a power map,
> $\deg x^e = \mathrm{wt}(e)$, is a standard fact of the Boolean-function literature; here it is
> backed only by the tests (every $e$ for $n \le 8$, and $n = 20$ for the inversion).

## Definitions

A function $f : \mathbb{F}_2^n \to \mathbb{F}_2$ has a unique expression

$$
f(x) = \sum_{u \subseteq \{0, \dots, n-1\}} a_u\, x^u, \qquad x^u = \prod_{i \in u} x_i,
\quad a_u \in \mathbb{F}_2 ,
$$

its **algebraic normal form**. The **algebraic degree** is $\max\{|u| : a_u \ne 0\}$, with $-1$ for
the zero function in this library; mathematically $-\infty$ is also common. For
$f : \mathbb{F}_2^n \to \mathbb{F}_2^m$ each output bit has its own degree, and the degree of $f$ is
their maximum.

Existence and uniqueness are the statement that evaluation is a bijection from the polynomials
with every exponent below $|K|$ onto the functions $K^n \to K$. For $K = \mathbb{F}_2$ these are
the multilinear polynomials:

```lean
-- polynomials whose degree in each variable is < card K
#check @MvPolynomial.R
-- evaluation from them to functions (σ → K) → K is onto ...
#check @MvPolynomial.range_evalᵢ
-- range (evalᵢ σ K) = ⊤
-- ... and injective
#check @MvPolynomial.ker_evalₗ
-- ker (evalᵢ σ K) = ⊥
```

The coefficients are given by Möbius inversion on the Boolean lattice: $f(x) = \sum_{u \subseteq x}
a_u$, so $a_u = \sum_{x \subseteq u} \mu(x, u) f(x)$ with $\mu(x, u) = (-1)^{|u| - |x|}$, which is
$1$ in characteristic 2:

$$
a_u = \sum_{x \subseteq u} f(x).
$$

```lean
#check @IncidenceAlgebra.moebius_inversion_bot
-- (h : ∀ x, g x = ∑ y ∈ Iic x, f y) : f x = ∑ y ∈ Iic x, mu 𝕜 y x * g y
```

A function on $\mathbb{F}_{2^n}$ is read through its bit encoding, $x = \sum_i x_i e_i$ with $e_i$
the unit vectors of the storage bits. The degree of a single output bit depends on that choice. The
maximum over the output bits does not depend on it: an $\mathbb{F}_2$-affine bijection on the
input preserves each bit's degree, and an affine bijection on the output takes linear combinations
of output bits, which cannot raise the maximum and, being invertible, cannot lower it. So
`algebraic_degree` is the same for nimbers, Conway, AES and rank-encoded fields. The tests check
this for $x^3$ composed with `embed` and for $x^7$.

## API

| function | result |
|---|---|
| `anf!(v)` | the Möbius transform in place, on a table of $2^n$ packed outputs (any `Unsigned`) |
| `anf(f, F)` | the table of `f` over `elements(F)`, transformed |
| `algebraic_degrees(f, F)`, `algebraic_degrees(coeffs, m)` | degree per output bit, `-1` if the bit is zero |
| `algebraic_degree(f, F)` | their maximum |

`f` may return a field element (its `bits`; $m$ is its degree), a `Bool` ($m = 1$) or an `Unsigned`
($m$ is the bit width). `anf`, `algebraic_degrees(f, F)` and `algebraic_degree` throw an
`ArgumentError` for $n > 20$. `anf!` takes any power-of-two length.

## Algorithm

The butterfly: for each bit $h = 1, 2, 4, \dots, 2^{n-1}$ and each index $x$ with that bit clear,
`v[x + h] ⊻= v[x]`. After the pass for bit $h$, `v[x]` holds the sum over the subsets of $x$ that
agree with $x$ above $h$; after all passes it holds $a_x$. That is $n 2^{n-1}$ XORs, done on the
packed outputs, so all $m \le 128$ output bits are transformed at once. The transform is its own
inverse, because a value counted twice cancels.

`algebraic_degrees` then makes one pass over the coefficients: for each nonzero $a_u$, each of its
set bits $i$ raises output $i$'s degree to at least $|u|$.

## What the tests check

`test/anf.jl`, 1,177 tests:

- **The butterfly against the definition.** For $n \le 10$ and three storage widths, `anf!`
  equals $a_u = \sum_{x \subseteq u} f(x)$ computed by enumerating the submasks of $u$, in
  $O(3^n)$. Applying `anf!` again gives the table back. The same comparison is made for
  `anf(f, F)` on five representations and for outputs of type `GF2`, `Bool` and `UInt16`.
- **Degrees from a hand-built table**, the zero function ($-1$), constants (0) and the identity
  (1 in every bit).
- **Known degrees on 15 fields:**
  - the fields are the nimbers up to $2^{16}$, `nim_field` $n \in \{3, 5, 6, 10, 12\}$,
    `conway_field` $n \in \{4, 6, 8, 9\}$ and AES;
  - random $\mathbb{F}_2$-affine maps have degree at most 1;
  - $ax + b$ with $a \ne 0$, the Frobenius and the absolute trace have degree 1;
  - $x^3$ has degree 2 and the inversion has degree $n - 1$;
  - **every** power map $x^e$, $1 \le e \le 2^n - 2$, has degree $\mathrm{wt}(e)$ for $n \le 8$;
  - the inversion on `nim_field(20)` has degree 19.
- **Invariance:** $x \mapsto \mathrm{embed}(F, x)^3$ has degree 2, and $x^7$ has degree 3 on both
  sides of an embedding.
- **Results promised to J12 and J14:**
  - the relative norm $N_{F/E}$ has degree $n/d$ on five pairs. This follows from the power-map
    rule, since $N_{F/E}(x) = x^{1 + 2^d + \dots + 2^{d(n/d - 1)}}$;
  - the transverse gate has degree exactly 2 on six splittings, and the projection $x \mapsto
    x_\perp$ has degree 1.

Not checked here: R8's claim about $N_{F/E}(Ax + b)$ for affine maps $A x + b$. R8 measures it.

## Categorical view

The ANF is Möbius inversion in the incidence algebra of the Boolean lattice $2^{[n]}$. The zeta
function $\zeta(x, u) = 1$ for $x \subseteq u$ maps coefficients to values, its inverse $\mu$ maps
values to coefficients. In characteristic 2 they coincide, which is why the same butterfly
computes both directions.

The lattice is a product of $n$ copies of $\{0 < 1\}$, and the incidence algebra of a product is
the tensor product of the factors' algebras (a standard fact, not formalized or cited here).
Hence the transform is the tensor power of the
$2 \times 2$ matrix $\left(\begin{smallmatrix}1 & 0\\ 1 & 1\end{smallmatrix}\right)$, applied one
factor (one bit $h$) at a time, and that is the butterfly. The same structure underlies the fast
Walsh–Hadamard transform, with $\left(\begin{smallmatrix}1 & 1\\ 1 & -1\end{smallmatrix}\right)$
over $\mathbb{Z}$.

## Contrast with $\mathbb{R}$ and $\mathbb{C}$

- **Every function is a polynomial.** Over $\mathbb{F}_2$ (any finite field) every function
  $K^n \to K$ is a polynomial, uniquely once exponents are bounded (`MvPolynomial.range_evalᵢ`,
  `MvPolynomial.ker_evalₗ`). Over $\mathbb{R}$ most functions are not polynomials, and a
  polynomial function determines its polynomial without any bound on exponents.
- **Degree is bounded by $n$**, the number of variables, because $x_i^2 = x_i$ on $\mathbb{F}_2$.
  Over $\mathbb{R}$ there is no such bound. Inversion, $1/x$ over $\mathbb{R}$, is no polynomial
  at all. On $\mathbb{F}_{2^n}$ it is the polynomial $x^{2^n - 2}$, of the largest degree a
  permutation can have for $n \ge 2$, namely $n - 1$. Every output bit of a permutation is
  balanced, so its top coefficient $a_{\{0, \dots, n-1\}} = \sum_x f(x) = 2^{n-1} \bmod 2$ is 0.
- **Degree is not differentiability.** Over $\mathbb{R}$, low degree means smooth and slowly
  varying. Over $\mathbb{F}_2$ the analogue is the discrete derivative $D_a f(x) = f(x + a) +
  f(x)$, which lowers the degree by at least one. J14's tests used exactly this, through vanishing
  third derivatives, to show that the gate is quadratic.

## Measurements

`bench/anf.jl`, Julia 1.13.1, `emeraldrapids` (the cloud container, 2026-12-17). Times are for the
butterfly on random tables in the field's storage type, and for `algebraic_degree` of the
inversion, which includes the $2^n$ inversions:

| F | $n$ | `anf!` (µs) | ns per XOR, $n 2^{n-1}$ of them | `algebraic_degree(inv)` (µs) |
|---|---|---|---|---|
| GF256 | 8 | 0.7 | 0.70 | 1.6 |
| nim_field(10) | 10 | 3.1 | 0.60 | 8.7 |
| nim_field(12) | 12 | 13.0 | 0.53 | 44.2 |
| GF2_16 | 16 | 171.1 | 0.33 | 930.0 |
| nim_field(18) | 18 | 837.0 | 0.35 | 16 309.3 |
| nim_field(20) | 20 | 5 734.5 | 0.55 | 62 712.6 |

Read-off:

- **The butterfly** costs 0.3 to 0.7 ns per XOR, so it is linear in $n 2^{n-1}$ up to $n = 20$:
  5.7 ms there.
- **The whole degree computation** is dominated by evaluating the function. At $n = 20$ it takes
  63 ms, 11 times the butterfly, because of the $2^{20}$ inversions and the table allocation.
- **Each extra bit** roughly doubles both, so $n = 24$ would take about a second (extrapolated, not measured) and $2^{24}$
  table entries. That is why the API stops at 20; R8 needs $n \le 12$.
