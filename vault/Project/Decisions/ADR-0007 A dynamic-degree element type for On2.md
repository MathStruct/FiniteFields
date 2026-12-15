#design #characteristic-2 #implementation

> **Status:** accepted (2026-12-15, maintainer: "Accept ADR-0006"; renumbered 0007 when `main`
> was merged into `dev-danielb`, which already had an ADR-0006); **implemented** the same day
> (J11 approved: "Build all of these!"), see `julia/FiniteFieldArithmetic.jl/src/dynnim.md`, with
> the measured costs against the estimates below. The name `DynNim` stays the working name until the
> maintainer chooses otherwise. The maintainer proposed the type (backlog
> J11, 2026-12-15) and asked for this ADR, with two questions: what higher degrees would cost, and
> whether to cap prime degrees at 127 while allowing composite degrees above 128. The proposal:
> one type `DynNim{W}` whose degree is a runtime value and whose storage width `W` (64-bit words)
> is a type parameter. Admissible degrees are those whose odd prime factors are all $\le 127$ and
> whose 2-part is $\le 128$, up to the width; rank data above 128 are generated on request, not
> shipped.

> Builds on: [[ADR-0005 Rank encoding of GF(2^n) in Conway's On2]] (the encoding),
> [[Canonical extension of the nimbers]] ("Results of R1": the towers, the $\alpha_u$ and their
> timings). Backlog: J11, J7. Scripts behind the numbers: `research/dynamic_degree/`
> (`towerdeg.py`, `stats.py`, `timing.jl`, `runtime.jl`). Literature: J. DiMuro, *On On_p*,
> arXiv:1108.0962v3, Theorem 3.1 (the generators $\chi_{u^k}$ and their relations).

## Context

Every degree is its own type today: `Nimber` for $n = 2^k$ and `Nim{N, T}` otherwise, with
$n \le 128$. Mixed products promote to `nim_field(lcm(m, n))` only when the lcm is $\le 128$, and
`reduce_field` is type-unstable by design. So code that chooses degrees at runtime dispatches at
runtime, and JET reports it. R5 (learning over an unknown subfield) would be such code.
The maintainer's idea is one type holding `(degree, rank)`, so values of different degrees
multiply without type conversions. The open point was "except the lcm gets too big".

## What higher degrees cost

### Which degrees need no new mathematics

The R1 tower for degree $L$ (`research/nimber_closure/rank_encoding.jl`) is built from a nimber
base field and the generators $\chi_r$ for the odd prime powers $r \,\|\, L$, closed under their
relations. Two things are needed:

- **odd primes $u \le 127$:** Lenstra's $\alpha_u$, all computed in R1;
- **prime powers above 128** (e.g. $3^5 = 243$): $\chi_{u^{k}}^{\,u} = \chi_{u^{k-1}}$ (DiMuro,
  Theorem 3.1), with no new $\alpha$;
- **2-part:** the base nimber field must contain $\mathbb{F}_{2^a}$ for the 2-part $a$, and the
  package's nimbers stop at $\mathbb{F}_{2^{128}}$. So $a \le 128$.

Under the maintainer's proposal (no prime degree above 127), **every degree whose odd prime
factors are $\le 127$ and whose 2-part is $\le 128$ can be computed with data we already have.** A
prime $u \ge 131$ would need a new $\alpha_u$; in R1 each $\alpha_u$ took seconds (3.6 s for
$u = 107$). What a field of such a prime degree would cost was not estimated.

### Preparing a degree: set by the tower degree, not by $L$

The cost of the rank data for $L$ is set by the degree $D(L)$ of its tower over $\mathbb{F}_2$:
the base degree times the product of the primes of the generators in the closure.
`towerdeg.py` reproduces R1's degrees, for example
$D(47) = 237\,820$, $D(107) = 884\,676$, $D(127) = 5\,334$. A few primes have long closures:

- $47 \to 23 \to 11 \to 5$ gives $D(47) = 237\,820$;
- $107 \to 53 \to 13 \to 3$ gives $D(107) = 884\,676$;
- 59 and 83 are similar (59 gives $D(59) = 143\,724$).

Combining such a prime with others multiplies these degrees.

| $L$ | 130 | 135 | 255 | 384 | 1155 | 4620 | 16 002 | 141 | 214, 321 | 329 | 535 |
|---|---|---|---|---|---|---|---|---|---|---|---|
| $D(L)$ | 780 | 540 | 2 040 | 384 | 4 620 | 4 620 | 16 002 | 713 460 | 884 676 | 4 994 220 | 4 423 380 |

For the degrees that mixing two fields of degree $\le 128$ produces (`stats.py`): 3 755 distinct
$\operatorname{lcm}(a, b) > 128$, the largest $127 \cdot 128 = 16\,256$.

| $D(L)$ | $\le 10^4$ | $10^4$–$10^6$ | $> 10^6$ |
|---|---|---|---|
| number of $L$ | 674 | 2 181 | 900 (21 of them above $10^{9}$) |

Measured (`timing.jl`, one run each, this container, Julia 1.13.1): the tower, the part bases,
the spanning set, the reduced echelon basis and $L$ tower products.

| $L$ | 130 | 135 | 210 | 255 | 330 | 384 | 462 | 924 | 1155 | 2310 | 4620 |
|---|---|---|---|---|---|---|---|---|---|---|---|
| $D(L)$ | 780 | 540 | 420 | 2 040 | 660 | 384 | 4 620 | 4 620 | 4 620 | 4 620 | 4 620 |
| seconds | 0.0 | 0.0 | 0.0 | 2.2 | 0.1 | 2.3 | 0.2 | 0.6 | 1.0 | 4.7 | 19.3 |

The 2.2 and 2.3 s are mostly compilation for a new base field. At fixed $D = 4\,620$ the echelon
step grows like $L^2$: 4.5 s at $L = 2310$, 19.0 s at $L = 4620$. **Not timed:**

- the search for the internal generator, the matrix of multiplication by it, and the
  embeddings of all divisors. R1's script holds ranks in `UInt128`, so these need it widened
  first;
- any $L$ with $D(L) > 5\,000$.

R1's whole computation took 107 s at $D = 237\,820$ and about an hour at $D = 884\,676$. So the
expectation, not measured, is that $D \lesssim 10^6$ is the practical limit. For about a quarter
of the pairwise lcms (the 900 with $D > 10^6$) no data could be prepared in reasonable time.
For each of 47, 59, 83 and 107, that covers its product with most other odd primes; the
exceptions are the primes already in its closure, plus a few small ones (for 47: 5, 11 and 23 from its closure, and 3).

### Computing in a degree above 128

A product converts both operands to the internal polynomial basis of $\mathbb{F}_{2^L}$, multiplies
there, and converts back (as `Nim` does). With $W = \lceil L/64 \rceil$ words, a conversion is a
byte-table linear map ($L/8$ lookups of $W$ words), and a product is a $W$-word carry-less
product with Barrett reduction (counted here as three such products). `runtime.jl` measures the
two kernels on their own, as a stand-in for the implementation. It ran once, with random tables.

| $L$ | 128 | 256 | 512 | 1155 | 2048 | 4096 |
|---|---|---|---|---|---|---|
| one map (ns) | 41 | 72 | 174 | 827 | 1 638 | 5 572 |
| one $W$-word product (ns) | 15 | 16 | 50 | 267 | 690 | 2 997 |
| estimated product, 3 maps + 3 products (ns) | 170 | 263 | 671 | 3 282 | 6 984 | 25 705 |
| byte table per map (MB) | 0.1 | 0.2 | 1.0 | 5.6 | 16 | 64 |

At $L = 128$ the estimate (170 ns) is about three times the tuned `Nim` product
(`nimfield.md`: 58 ns at $n = 127$), so read the column as a pessimistic expectation. The
shape is clear all the same: time and table memory grow like $L^2$. Products cost about
0.3 µs at 256 bits, 3 µs at 1155 and 26 µs at 4096, and every degree in use needs megabytes of
tables once it is above about 1000. **Above 128, scalar products are microseconds, and only a
few degrees can be resident at once.**

## Options considered

1. **Cap at 128** (J11 as first written): `DynNim` holds `(d::UInt8, r::UInt128)`, and an lcm
   above 128 throws. Simple; the data exist. As measured, `sizeof` is 32 bytes (`UInt128`
   aligns to 16), not the 17 the backlog estimated.
2. **Width as a type parameter, degree at runtime** (chosen): `DynNim{W}` holds
   `(d::UInt16, r::NTuple{W, UInt64})`, so any admissible $L \le 64W$ works. `DynNim{2}` covers
   today's fields in 24 bytes (`sizeof`, measured) and `DynNim{16}` covers up to 1024. The type is
   fixed for a computation, so the code stays type-stable; only the degree varies.
3. **Unbounded storage** (`Vector{UInt64}` or `BigInt` ranks): any degree, but every operation
   allocates, and the type is not `isbits`. That is J7's territory (an unbounded
   $\overline{\mathbb{F}}_2$), not this type's.
4. **A small union** (`isbits` up to 128, a heap type above): small unions are union-split, but
   the return type of `*` then depends on the values, which is what J11 was meant to remove.

## Decision

Option 2, with these rules:

- **Admissible degree:** $L \le 64W$, every odd prime factor of $L$ at most 127 (the
  maintainer's cap: 127 is the largest prime degree), and 2-part at most 128. Prime degrees
  are exactly those of today's fields, and composite degrees above 128 are allowed.
- **Data:** degrees $\le 128$ use R1's data, as `Nim` does. Data for a degree above 128 are
  generated **on request** by an extension of R1's script (ranks wider than `UInt128`), written
  to a cache directory, and loaded at first use. None are shipped, and nothing is generated
  silently during arithmetic. A degree without data throws an error that names the generating
  command.
- **Arithmetic:** `+` embeds both operands into degree $\operatorname{lcm}(d_1, d_2)$ and XORs;
  `*` embeds, multiplies and converts back. Embeddings $\mathbb{F}_{2^{d}} \to$ (internal
  basis of $\mathbb{F}_{2^L}$) are precomposed into one table per pair, so a product is three maps
  and one product, as for `Nim`. Per-degree data sit in a table indexed by degree, with no
  `Val(L)` and no `@generated` constants. The kernels loop over $W$ words, so dispatch is static.
- **Overflow:** an lcm that is not admissible, or has no data, throws. Throwing keeps the
  return type, so the code stays type-stable.
- **Equality, hashing, `reduce`:** through the smallest field, as for `Nim`, and agreeing
  with `Nim`'s and `Nimber`'s `hash`. `reduce(x)` lowers `d` to `minimal_degree(x)` and keeps
  the type.
- **Boundary:** conversions to and from `Nim`/`Nimber` (from `DynNim` the result type depends on
  the degree, so the conversion goes at the edge of a computation). Bulk data stay in the static
  types.
- **Name:** `DynNim` is a working name; `On2Element` is an alternative. The maintainer chooses.

## Consequences

- R5 needs only `DynNim{2}`: when learning over the subfields of a fixed $\mathbb{F}_{2^n}$, every
  degree divides $n \le 128$, so the lcm never exceeds $n$. Degrees above 128 arise only when
  unrelated fields mix.
- Generating data above 128 needs R1's tower code (`research/nimber_closure/On2.jl`), which is
  research code, not tested to package standard. Either it stays a research script that writes
  data files, or it moves into a package with tests. This is the main cost of going above 128.
- Tests first: agreement with `Nim{N, T}` on every degree $\le 128$ (products, inverses,
  embeddings, hashes), field axioms on a sample of degrees above 128, `@inferred` and JET on the
  mixed-degree paths. Benchmarks before the code: `DynNim{2}` against `Nim{L, T}` on the same
  degree, and an R5-style mixed loop.
- J7 (the unbounded $\overline{\mathbb{F}}_2$) keeps its own design; this type could be its
  representation for admissible degrees.

## Implemented (2026-12-15)

As decided: `DynNim{W}`, `(d::UInt16, r::NTuple{W, UInt64})`, 24 bytes for `W = 2`; admissible
degrees as above; per-degree byte tables built on first use, indexed by degree; inclusions
precomposed with the change of basis per pair of degrees. Data above 128: `load_nim_degree!`
reads the output of `research/dynamic_degree/rank_wide.jl` (R1 with `BigInt` ranks; identical to
R1's files for $n = 12, 30, 60$). Measured (`bench/dynnim.jl`) against the estimates of
*What higher degrees cost*: products 0.08 µs at 128 (estimate 0.17), 0.18 µs at 255 (0.26 at 256),
2.7 µs at 1155 (3.3); generating the data for 255, 384 and 1155 took 3–4 s each (the estimate
from the partial pipeline: seconds for $D \le 4\,620$). Details and checks in `src/dynnim.md`.

## Not checked

- Products in $\mathbb{F}_{2^L}$ for $L > 128$. Only the steps listed were timed, and no rank
  data above 128 exist yet.
- Whether the echelon basis for $L > 128$ is order-preserving. The proof sketch of ADR-0005 does
  not depend on $L$, but the brute-force check covered small fields only.
- The runtime numbers come from a microbenchmark, not from an implementation, and from one run
  each on one machine.
- The feasibility limit $D \lesssim 10^6$ is extrapolated from three R1 timings.
