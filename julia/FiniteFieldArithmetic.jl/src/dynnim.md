#implementation #characteristic-2 #design

> J11 (ADR-0007): `DynNim{W}`, one concrete type for the elements of every finite subfield
> $\mathbb{F}_{2^d} \subset \mathbf{On}_2$ with $d \le 64W$: the degree is a runtime value, mixed
> degrees are computed in the field of their lcm, and code that mixes degrees is type-stable.
> Degrees up to 128 work out of the box (R1 data); larger admissible degrees after loading data
> generated on request.

> Sources: [[ADR-0007 A dynamic-degree element type for On2]] (design and cost estimates);
> [[ADR-0005 Rank encoding of GF(2^n) in Conway's On2]] (ranks); [[Canonical extension of the nimbers]]
> (R1 data). code: `src/dynnim.jl`. tests: `test/dynnim.jl` (fixtures `test/data/nim_130.txt`,
> `nim_135.txt`), JET in `test/jet.jl`. benchmark: `bench/dynnim.jl`. data above 128:
> `research/dynamic_degree/rank_wide.jl`.

## The type

`DynNim{W}` stores `(d::UInt16, r::NTuple{W, UInt64})`: the degree and the rank (ADR-0005) of the
element in $\mathbb{F}_{2^d}$, so $d \le 64W$. `DynNim(d, r)` is `DynNim{2}`, 24 bytes
(`sizeof`, tested), every $d \le 128$. Constructors check that $d$ is **admissible**
(`is_admissible_degree`: 2-part $\le 128$, odd prime factors $\le 127$, ADR-0007) and that
$r < 2^d$. Conversions: `DynNim(a)` for `a::Nim` or `a::Nimber`; `to_static(x)` back
(type-unstable by design, degree $\le 128$). Printing is hexadecimal with the field always named
(`0x05 ∈ GF(2^7)`), because the type does not say which field.

## Arithmetic

Per degree $L$ (built on first use, `DegreeData{W}`), three linear maps as byte tables of
`NTuple{W, UInt64}`:

- `to`: rank $\to$ coordinates in $1, g, \dots, g^{L-1}$ ($g$ the internal generator of R1);
- `from2`: an *unreduced* product of two such polynomials ($2L - 1$ coefficients) $\to$ rank, i.e.
  reduction modulo the minimal polynomial of $g$ and the change back to ranks in one map;
- `frob`: rank $\to$ rank of the square.

A product with degrees $m, n$ and $L = \operatorname{lcm}(m, n)$ is
`from2(clmul(to'(x), to'(y)))`, where `to'` is `to` itself or, for $m < L$, the inclusion
$\mathbb{F}_{2^m} \subset \mathbb{F}_{2^L}$ precomposed with `to` (one table per pair $(m, L)$, built
on first use). The carry-less product of two $W$-word polynomials is $W^2$ `clmul64` calls. A sum
is XOR for equal degrees and XOR after the inclusions otherwise. The inverse is Itoh–Tsujii on
the Frobenius map: $x^{-1} = (x^{2^{L-1}-1})^2$ with $\beta_{2k} = \beta_k^{2^k}\beta_k$ and
$\beta_{k+1} = \beta_k^2 x$, about $L - 1$ table lookups of `frob` and $2\log_2 L$ products.

`minimal_degree(x)` tries the divisors $d < L$ from the smallest: $x \in \mathbb{F}_{2^d}$ iff
`incl(res(x)) == x`, where `res` is a left inverse of the inclusion (projection onto the pivot bits
of a reduced echelon basis of its image). `reduce_degree(x)` returns `res(x)` at that degree, the same
type. `==` compares equal degrees bitwise and otherwise the reduced forms; `hash` reduces first and
then hashes exactly as `Nimber` (smallest degree a power of two) or `Nim` do, so equal ordinals hash
equally across all three types (tested).

**Type stability.** Everything after the first use of a width, a degree or a pair of degrees is
type-stable: JET's `@test_opt` passes on `*`, `+`, `inv`, `/`, `^`, `minimal_degree`,
`reduce_degree` for `W = 2, 3` (`test/jet.jl`), and the products sit in DispatchDoctor's `@stable`
blocks. The preparation (BigInt linear algebra; `nim_field(d)` for $d = 2^k$, type-unstable by
design) runs in `@noinline` functions called through `invokelatest`, so it is outside the
inferred hot path. Shared state: one `DynState{W}` per width (a constant for `W = 2`); degree
tables in a vector indexed by degree, pair tables in a copy-on-write `Dict`, both filled under a
lock, so concurrent first uses are safe (by construction; not stress-tested).

## Data

- $L \le 128$, not a power of two: `NIM_C`, `NIM_LOW`, `NIM_EMB` of `src/nim_data.jl` (R1).
- $L = 2^k$: ranks are nimbers; the generator (first $2^j$ of degree $L$) and its powers are
  computed with the `Nimber` arithmetic at first use; inclusions are zero extensions.
- $L > 128$ (admissible, $L \le 64W$): `load_nim_degree!(DynNim{W}, path)` reads a file written by
  `research/dynamic_degree/rank_wide.jl`, R1's algorithm with `BigInt` ranks (same output format).
  Nothing above 128 is shipped (ADR-0007); the tests use two fixtures, 130 and 135.

**Checks of the wide pipeline.** For $n = 12, 30, 60$ its output is byte-identical to R1's files.
Above 128 (`test/dynnim.jl` for 130 and 135; a one-off script for 255, 384, 1155): associativity,
distributivity and inverses on random elements; every inclusion from a divisor $\le 128$ is a ring
homomorphism and is compatible with `reduce_degree`; ranks $0 \dots 3$ of $\mathbb{F}_4$ are
ranks $0 \dots 3$ of $\mathbb{F}_{2^L}$ for even $L$; and **$\mathbb{F}_{2^{128}} \subset
\mathbb{F}_{2^{384}}$ is the identity on ranks** (20 random elements), as it must be since
$\mathbb{F}_{2^{128}}$ is an initial segment of $\mathbf{On}_2$. Not checked: rank = ordinal
position by brute force above 128 (impossible at that size; R2's proof covers every finite
subfield); the 1155 run's inclusions from divisors above 128 (385, 231, 165, …) beyond their
shape.

## Measured (bench/dynnim.jl, 2026-12-15)

Julia 1.13.1, 4 cores reported as `graniterapids`, BenchmarkTools, single runs. Latency chains
`x = x * y + y` (ns per step) against the static types:

| case | static | `DynNim` |
|---|---|---|
| same degree 3 | 10.1 | 29.0 |
| same degree 8 (nimber table) | 1.7 | 29.7 |
| same degree 12 | 13.9 | 31.4 |
| same degree 64 | 18.2 | 51.9 |
| same degree 127 | 53.2 | 82.1 |
| same degree 128 | 45.0 | 80.7 |
| mixed 3 × 5 → 15 (one product) | 6.4 | 35.9 |
| mixed 24 × 40 → 120 | 68.3 | 59.5 |
| 1024 products + sums, random degrees dividing 12 (`Vector{Any}` vs `Vector{DynNim}`) | 153.7 | 48.4 |

Inverses (ns): degree 8: 1.8 vs 122.5; 12: 28.9 vs 183; 64: 38.3 vs 997; 127: 365 vs 2 710.

Above 128 (`DynNim{W}`, $W = \lceil L/64 \rceil$): product / inverse / first use (table building,
including compilation for a new $W$):

| $L$ | $W$ | product (ns) | inverse (µs) | first use (s) |
|---|---|---|---|---|
| 130 | 3 | 104 | 4.8 | 0.42 |
| 135 | 3 | 111 | 5.1 | < 0.01 |
| 255 | 4 | 183 | 13.2 | 0.32 |
| 384 | 6 | 357 | 35.1 | 0.44 |
| 1155 | 19 | 2 730 | 845 | 1.0 |

So: `DynNim` costs 1.5–17× a static product of the same degree (the static nimber tables at
degree 8 are the extreme), but code that mixes degrees and would otherwise hold `Any` is about 3×
faster with it. ADR-0007's estimates were 0.17 µs at 128, 0.26 at 256, 3.3 at 1155: measured
0.08, 0.18, 2.7. Generating the data with `rank_wide.jl`: 3–4 s each for 255, 384, 1155 (plus
their divisors), 12 s for 12, 30, 60, 130, 135 together.

Not measured: profiles (no `Profile` run; where the 30 ns floor at small degrees goes is not
known, expected: three table walks and the state lookups); other machines; thread contention.
