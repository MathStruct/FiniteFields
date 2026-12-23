#overview

> Julia in the project backlog. See [[Project/Backlog|Backlog]] for the full index.

## J — Julia (`FiniteFieldArithmetic.jl`)

- **J10 — Rank-encoded fields, remaining** (approved 2026-11-21; the type is done, see *Done*):
  faster `minimal_degree`/`hash` (Frobenius-power byte tables per maximal divisor; now 1.7 µs at
  $n = 126$); bulk operations (`MulBy`, matrix products, bitsliced vectors) for `Nim`, converting
  once at the boundary. (`embed` between `Nim` and the Conway fields: done 2026-11-21, see *Done*.)
- **J1a — Representations, remaining** (approved 2026-11-21; first part done, see *Done*):
  nimbers for $n = 2^k$, Conway polynomials for every $n$ (pseudo-Conway beyond the tables),
  standard polynomials (AES, GHASH, ...); selected by a type parameter; conversion maps between
  them. **Decided (2026-11-19):** nimbers default, Conway secondary, the others alternatives.
  Printing always hex; the REPL adds the field when it does not fill its storage. Open:
  - **isomorphisms between AES/GHASH (any `poly_field`) and the compatible system**: option (c)
    of 2026-11-21, approved as low priority ("I'm ok with (c) however … I do not care about
    cryptography that much"): `isomorphisms(G, F)` gives all $n$, ordered by the rank of the
    image of $x$, and `embed` uses the one of least rank;
  - whether Conway fields of different degrees should promote (and compare equal) through
    `embed`, as nimbers do; that needs `hash` through the smallest subfield (J9b).
  (Bulk operations for `PolyElement` — `MulBy`, `ConstMulStrategy`, matrix products — done
  2026-12-23, see *Done*.)
- **J1b — Arbitrary $n$:** a function (or macro, if a function cannot give type stability) that
  constructs $\mathbb{F}_{2^n}$ for any $n$: picks the smallest fitting `UInt` for $n \le 128$,
  multi-word storage above; finds an irreducible polynomial (low-weight trinomial or pentanomial
  search with an irreducibility test) or takes a Conway polynomial from a table.
- **J2 — Multiplication strategies**, selected by dispatch and compared by benchmark; both table
  and computed variants where possible (maintainer, 2026-11-19), small fields probably tables
  only: shift-and-add, log/antilog tables (small $n$), carry-less multiplication (x86 `PCLMULQDQ`, ARM `PMULL` via LLVM
  intrinsics), reduction for sparse polynomials; profiled.
- **J3 — Inversion and division, remaining** (approved 2026-11-21; strategies done, see
  *Done*): division without a separate inverse (Euclid started at $s_1 = x$ gives $x/y$
  directly; `/` is still `x * inv(y)`); a faster Euclid (branch-free, or several quotient bits
  per step); bulk inversion (Montgomery's trick: $3(k-1)$ products and one inverse for $k$
  elements).
- **J4 — $\mathbb{F}_p$** in the smallest fitting `UInt`; Barrett/Montgomery as options.
- **J5 — $\mathbb{F}_{p^n}$ generic.**
- **J6 — Constant time:** not a goal. Document which strategies happen to be constant-time; do not
  engineer for it.
- **J8b — Bulk, remaining** (after J8; approved 2026-11-20; packing, the cache-blocking
  measurement, the bitsliced matrix product and bitsliced vectors at every level done, see
  *Done*): ARM `PMULL`; GPU kernels (needs a GPU to test).
- **J8f — Fewer carry-less products in `CLMulMatMul`** (proposed 2026-11-20, not approved): the
  matrix product is bound by `PCLMULQDQ` throughput, not by the caches (`src/bulk.md`, "Larger
  sizes and cache blocking"). Two terms per 64-bit product at GF(2^16) ($a_1 + a_2x^{32}$ times
  $b_2 + b_1x^{32}$); `VPCLMULQDQ` (four products per AVX-512 instruction) at every level.
  Tests and benchmark first, as usual.
- **J7 — $\overline{\mathbb{F}}_2$ ("$n = \infty$"):** every element lives in some finite
  $\mathbb{F}_{2^n}$, so elements carry their degree and an operation embeds both operands into
  $\mathbb{F}_{2^{\operatorname{lcm}(m,n)}}$ through Conway polynomials (pseudo-Conway beyond the
  tables). Exact, not fast; sizes grow with the lcm. The nimber quadratic closure (all
  $2^{2^k}$) is the cheap special case. After J1–J3. Lean counterpart:
  `AlgebraicClosure (ZMod 2)`.
- **J11 — Dynamic degrees, remaining** (approved 2026-12-15: "Build all of these!"; the type is
  done, see *Done*): profile the ~30 ns floor of a `DynNim` product at small degrees (three table
  walks and state lookups, unprofiled); a thread-contention test of the first-use preparation;
  `DynNim` ↔ Conway fields (`embed`); whether to ship data for a few degrees above 128 (ADR-0007
  says no; generating takes seconds).
- **J9b — Smallest field for the Conway representation and the others** (requested by the
  maintainer 2026-11-20, to be implemented with or after J1a/J1b; $\overline{\mathbb{F}}_2$ after
  J7; the nimber part, J9, is done): for an element `x` of a Conway field $\mathbb{F}_{2^k}$ (any
  $k$, not only powers of two), the caller can ask for either
  - the **integer** `minimal_degree(x)` $= d = [\mathbb{F}_2(x) : \mathbb{F}_2]$, the smallest
    $d \mid k$ with $x^{2^d} = x$ (type-stable), or
  - the **smallest containing field type**: `reduce_field(x)`, `x` as an element of the Conway
    field $\mathbb{F}_{2^d}$ (its type depends on the value, so type-unstable as for nimbers),
    through the Conway compatibility: $x$ is written in powers of
    $\beta = \alpha_k^{(2^k-1)/(2^d-1)}$, which the compatibility of Conway polynomials identifies
    with the generator $\alpha_d$ of $\mathbb{F}_{2^d}$.

  `minimal_level` has no Conway counterpart unless $k$ is a power of two. The divisors of $k$ can
  be tried from the smallest (or the largest proper ones ruled out first); measure which.
  Tests first, with the Frobenius oracle of `test/subfield.jl`; for $k = 2^j$, also cross-checked
  against the nimber results through the isomorphism of J1a.

The next five are the library prerequisites of the subfield-geometry round R7–R12 above
(proposed and approved 2026-12-17; J12–J16 done, see *Done*). They are general field features, not learning code,
so they belong in `FiniteFieldArithmetic.jl`; each needs tests, a note beside its source, and
the usual Aqua/JET gates.

- **J12b — Nimber norms by the tower recursion** (proposed 2026-12-17 while measuring J12, **not
  approved**): for nimber levels $E \subset F$, $N_{F/E}$ as the composite of the
  quadratic norms $N(a_1 X + a_0) = a_1^2 \cdot F/2 + a_0 a_1 + a_0^2$ that the nimber `inv`
  already uses (`nimber.jl`). Today's generic chain costs 450 ns for GF16 ⊂ GF2_128, `inv` 159 ns
  (`src/traceform.md`, "Measurements"). Benchmark first; adopt only if faster.
- **J13b — Fast Frobenius powers for `DynNim`** (proposed 2026-12-17 while measuring J13, **not
  approved**): `frobenius(x::DynNim, k)` applies the stored squaring map $k \bmod n$ times (1.0 µs
  for $\sigma^{64}$ at degree 128, against 17 ns for the static `GF2_128` with tables of
  $\sigma^{2^j}$; `src/frobenius.md`, "Measurements"). Cache the maps of $\sigma^{2^j}$ per degree
  in `DynState` and apply one per set bit of $k$. Only worth it once a caller needs large $k$ on
  `DynNim`.
- **J16b — `FieldPoly` products through `MulBy`** (proposed 2026-12-17 while measuring J16, **not
  approved**): at `GF2_64` and `GF2_128` a `FieldPoly` product or gcd is bound by the scalar `*`
  (19 and 40 ns), while `MulBy` costs 2.0 and 11 ns per product after a 2.4 or 8.4 µs build; each
  row of a product and each reduction step uses one constant $d + 1$ times, so it should pay from
  about $d \approx 140$ (`GF2_64`) or $300$ (`GF2_128`), an estimate (`src/polynomial.md`,
  "Measurements"). Select by degree; benchmark first. Only worth it once a caller needs such
  degrees.
