#overview

> Done in the project backlog. See [[Project/Backlog|Backlog]] for the full index.

## Done

- **R14 — Implicit relation learning and branch sampling** (added 2026-12-17, protocol drafted,
  approved 2026-12-26). Can a learner recover a relation rather than a directed
  function, answer both polarities, and sample every branch? Use the normalized Artin-Schreier
  relation
  $$r_{b,c}(x,y)=y^2+y+bx+c=0,\qquad b\ne0,$$
  over $F=\mathbb F_{2^n}$, with $b,c\in\mathbb F_{2^d}$ and $d\mid n$ hidden from the learner.
  For fixed $x$, there are two roots $y$ when $\operatorname{Tr}_{F/\mathbb F_2}(bx+c)=0$ and no
  root otherwise; the two roots differ by $1$. For fixed $y$, $x=(y^2+y+c)/b$ is unique. Every
  observed pair gives the linear equation $b x_i+c=y_i^2+y_i$, so `SubfieldLattice.subfield_solve`
  and `srm` apply directly.
  - Fields `nim_field(4)`, `nim_field(6)` and `GF256`, every $d\mid n$, with exhaustive ground
    truth over $F^2$; ten seeded targets per cell and a field-dependent grid
    $m\in\{1,2,4,8,16,32\}$ truncated to the available pool.
  - Data regimes: uniform relation points, and single-branch points with one root per distinct
    sampled $x$, using both first-root and random-root selection. Compare relation SRM with
    directed polynomial SRM of degrees $1,2,4$ and a same-coefficients single-root ablation;
    R11's ES is a secondary control, not a prerequisite.
  - Report exact zero-set recovery, recovered $d$ against
    $\operatorname{lcm}(\texttt{minimal\_degree}(b),\texttt{minimal\_degree}(c))$, forward
    root-set equality, inverse accuracy, branch recall on two-root inputs, generated support and
    total variation against the exact uniform relation distribution, and runtime. Distinguish
    exact model metrics from Monte Carlo sampler diagnostics.
  - Primary expectation, to be tested rather than assumed: once the linear system has full rank,
    single-branch data determine $(b,c)$ and hence the unobserved branch. The fixed full-field
    solver should succeed from two distinct $x$ values; a directed predictor returns at most one
    of the two forward roots. Protocol: `research/finite_learning/r14_protocol.md`. Latent
    coordinates, label noise and intractable normalisation are separate follow-ups.
  Completed 2026-12-27. See `research/finite_learning/results/r14_summary.md`.
- **J16b — Large FieldPoly products and reduction** (2026-12-27). Reuse
  `MulBy` tables for rows of at least 192 products in `GF2_64` and 384 in
  `GF2_128`. See `src/polynomial.md` and `bench/polynomial_large.jl`.
- **R13 — Active learning over the subfield lattice** (added 2026-12-17, approved 2026-12-26). Can a learner choose inputs that reduce the number of labels needed
  to identify both the target function and its smallest coefficient subfield?
  Reuse R10 setup A and R9's rational decoder after resolving the pole cases in the
  review findings below. See [[Learning as decoding]] and [[Subfield-guided learning]].
  - Pair trials by target and query budget. Compare uniform random inputs, one representative
    per fresh full-length Frobenius orbit, adaptive queries where surviving hypotheses
    disagree most, and a control that queries distinct conjugates within the same orbit.
  - First supply the coefficient degree $d$ as a baseline. Then hide it and track candidate
    divisors of $n$. In the hidden setting, score orbit coverage across candidate divisors
    without using the true $d$. Charge one label per queried input.
  - Report queries to exact recovery, success rates by budget, smallest-subfield recovery,
    regular orbit mass, certification and runtime. Check predictions exhaustively over
    the field, reporting errors at poles separately from errors elsewhere.
  Completed 2026-12-26 on GF(16). See [[Subfield-guided learning#R13 on GF(16)]]
  and `research/finite_learning/r13_protocol.md`.

- **J10 — Bulk operations for rank-encoded fields** (2026-12-26). `MulBy`, constant
  broadcasts, matrix and vector products, and polynomial-coordinate bitsliced vectors.
  See `src/nimbulk.md`, `test/nimbulk.jl`, and `bench/nimbulk.jl`.

- **J10 — Faster `Nim` minimal degree and hashing** (2026-12-26). Byte tables test
  membership in embedded subfields. Full-degree ranks hash directly. See
  `src/nimfield.md` and `bench/nim_degree.jl` for measurements.

- **J3 — Faster Euclid, direct division, and bulk inversion (Montgomery's trick)** (approved
  2026-11-21 with J3; done 2026-12-23): single-loop branch-free MSB Euclid (`euclid_msb64`,
  3-phase `euclid_msb128`, 1.6–2.7× faster; now `default_inv_strategy` for `PolyElement` above
  degree 16, beating `ItohTsujii` on 11/12 measured degrees with zero table memory), direct
  division `divide(s, x, y)` without a separate inverse (`LogTable` antilog subtraction for
  $N \le 16$, unreduced MSB Euclid + single reduction for $N \le 64$, branch-free LSB
  Bernstein–Yang `divsteps` for $65 \le N \le 128$, plus `Nimber` and `Nim` methods; `/` selects
  the fastest path per degree), and exported `batch_inv`/`batch_inv!` + `BulkInvStrategy`
  (`ScalarInv`, 4-lane cache-blocked `MontgomeryInv`, polynomial-basis Montgomery for `GF2_64`,
  `GF2_128`, and `Nim`) hooked into standalone `inv.(a)` / `dst .= inv.(a)` via `BulkInvStyle`
  (2.0–12.4× speedup at $L = 4096$, zero allocations for fused broadcasts and out-of-place
  `PolyElement`). Code `src/inversion.jl` and `src/nimfield.jl`, note `src/inversion.md`, tests
  `test/inversion.jl` and `test/jet.jl`, benchmark `bench/inversion.jl`.

- **J1a — Bulk operations for `PolyElement`** (approved 2026-11-21 with J1a; done 2026-12-23):
  `MulBy(c::PolyElement)` with $256 \times \lceil N/8 \rceil$ byte tables (table copy for
  $N \le 8$, shift-XOR stepping + in-place doubling above), `ConstMulStrategy` broadcast hooks
  (`ScalarConstMul` for $N \le 8$ and $N > 96$, `LazyMulBy` for $9 \le N \le 96$), and matrix
  products (`matmul!`, `LinearAlgebra.mul!`, `*`) with `ScalarMatMul`, `TableMatMul`, direct
  conversion-free `CLMulMatMul` (column path + exact Barrett reduction), and arbitrary-degree
  Boothby–Bradshaw `BitslicedMatMul` (Karatsuba over $\mathbb{F}_2[x]$ + linear reduction mod
  $f$; default by size via `BySizeMatMul`). Also fixed mixed-type right-constant lazy broadcast
  operand ordering (`ConstTimes{F, Left}` / `RightMulBy`) for both `Nimber` and `PolyElement`.
  Code `src/polybulk.jl` (with shared hooks in `src/nimber_fast.jl`, `src/bulk.jl`,
  `src/bitsliced_matmul.jl`), note `src/polybulk.md`, tests `test/polybulk.jl`, benchmark
  `bench/polybulk.jl`.

- The site publishes the package README and implementation notes under `/julia/`. Julia Markdown
  edits trigger the Pages workflow on `main`.

- **R12 — The two research notes after R7–R11** (approved 2026-12-17 with R7–R12; done
  2026-12-23): updated [[Subfield-guided learning]] (replaced the Galois-orbit conjecture with the
  multiplicative-metric obstruction theorem via `FiniteField.pow_card_sub_one_eq_one`, and
  documented the $\sigma$ alternatives with their measured outcomes from R8/R11) and
  [[Learning as decoding]] (added "Results of R10" with thresholds, pole/inner-zero notes and
  runtimes from `r6_summary.md`/`r6_rates.csv`, and answered Open Question 3 with the
  three-regime boundary). Completes the subfield-geometry round J12–J16, R7–R12.

- **J16 — Univariate polynomials over a binary field** (approved and done 2026-12-17): exported
  `FieldPoly{F}` (dense, trimmed coefficients lowest first, over any `BinaryFieldElement`),
  `coefficients`, `leading_coefficient`, `monic`, with methods of `degree` (`-1` for zero), `+`,
  `-`, `*`, `^`, evaluation `p(x)` (Horner, also at a point of a nimber extension), `divrem`, `div`,
  `rem`, `gcd` (monic, in-place Euclid), `gcdx` (Bézout) and `powermod`. Tested: ring axioms,
  evaluation, $a = qb + r$ with $\deg r < \deg b$, the gcd's universal property, Bézout and the
  cofactor degree bounds on 13 fields; Rabin's test written with `FieldPoly{GF2}` agrees with
  `polyfield.jl`'s `is_irreducible_poly` on every polynomial of degree $\le 9$; the `GF2_16`/`GF2_32`
  moduli split as `find_root` assumes. Bound by the scalar product ($\approx d^2$ of them; gcd of
  degree 128: 9 µs `GF256`, 674 µs `GF2_128`). The private gcds stay; the note says what replacing
  them would need. Note `src/polynomial.md`, tests `test/polynomial.jl`, benchmark
  `bench/polynomial.jl`.
- **J15 — Algebraic normal form and Boolean algebraic degree** (approved and done 2026-12-17):
  exported `anf!` (in-place Möbius butterfly on a table of $2^n$ packed outputs, an involution),
  `anf(f, F)`, `algebraic_degrees` (per output bit, `-1` for a zero bit) and `algebraic_degree`.
  Exhaustive, limited to $n \le 20$ (5.7 ms butterfly, 63 ms for the inversion's degree at
  $n = 20$). Tested against subset sums, and $\deg x^e = \mathrm{wt}(e)$ for every $e$, $n \le 8$;
  also the norm (degree $n/d$) and the J14 gate (degree 2). Note `src/anf.md`, tests
  `test/anf.jl`, benchmark `bench/anf.jl`.
- **J14 — Subfield splittings and the transverse gate** (approved and done 2026-12-17):
  `SubfieldSplitting(F, d; kind)` for every static representation: $F = E \oplus E^\perp$ with
  $E^\perp = \ker \mathrm{Tr}_{F/E}$ (`:trace`, $n/d$ odd, canonical) or the non-pivot unit
  vectors of $E$'s reduced echelon form (`:coordinate`; for nimbers the upper bits; for $n/d$ even
  outside the nimbers not canonical, pinned example $\mathbb{F}_8 \subset$ `nim_field(6)`).
  `split_subfield`, `splitting_bases`, `transverse_coordinates`, `transverse_weight` and
  `transverse_gate` ($\tilde\sigma(c) = $ `c & (c >> 1)`: quadratic, weight drops by $\ge 1$ per
  step, fixes $E$; our choice, the backlog fixed none; any `g` accepted). Two byte-table lookups per
  call, 6–29 ns at 64–128 bits. `DynNim` not covered. Note `src/splitting.md`, tests
  `test/splitting.jl`, benchmark `bench/splitting.jl`.
- **J13 — The Frobenius as public API, and additive subfield distances** (approved and done
  2026-12-17): exported `frobenius(x)`, `frobenius(x, k)` ($x^{2^{k \bmod n}}$, negative $k$
  inverse) for every `BinaryFieldElement` and `DynNim`, `frobenius_syndrome(x, d)` $= x^{2^d} + x$
  (kernel $\mathbb{F}_{2^{\gcd(d,n)}}$), `syndrome_weight(x, d)` (its Hamming weight: zero set the
  subfield, constant on cosets, subadditive) and `level_distance(x::Nimber, j)` (high-bit length,
  ultrametric). Static fields: one byte table of $\sigma^{2^j}$ per set bit of $k$, 2–17 ns
  for $\sigma^{n/2}$ up to 128 bits (32 squarings on GF2_64: 682 ns); the square uses the table
  where it beats `x * x` (GF2_32 and above, `Nim`). Note `src/frobenius.md`, tests
  `test/frobenius.jl`, benchmark `bench/frobenius.jl`. `SubfieldLattice.frob` (research) now
  calls `frobenius`. Proposed from it: J13b.
- **J12 — Trace and norm** (approved and done 2026-12-17): exported `field_trace` and
  `field_norm` (names chosen to avoid `LinearAlgebra.tr`/`norm`): absolute (`GF2` result) for every
  `BinaryFieldElement`, relative `field_trace(E, x)` returning an `E` wherever `embed(F, ::E)` is a
  standard inclusion (nimber levels, `nim_field`, Conway fields and their mixtures; AES/GHASH only
  absolute), and `field_trace(x::DynNim, d)`. Absolute trace a masked parity, relative trace one
  byte-table map built at compile time, relative norm an Itoh–Tsujii-shaped chain on $k = n/d$
  with Frobenius tables. Trace 0.1–12 ns (25–700× the definition), norm 3–30× the definition.
  Tests (`test/trace.jl`, about 396 000 checks) against the definitions, the properties of
  Lidl–Niederreiter Thm. 2.23/2.28, transitivity in nine towers, agreement across
  representations; JET `@test_opt`. Details in `src/traceform.md`.
- **J11 — `DynNim{W}`, a dynamic-degree element type for $\mathbf{On}_2$** (proposed by the
  maintainer, ADR-0007 accepted, approved and done 2026-12-15): one concrete type
  `(d::UInt16, r::NTuple{W, UInt64})` (24 bytes for `W = 2`); mixed degrees computed in the field
  of the lcm; `minimal_degree`, `reduce_degree` (type-stable), `==`/`hash` agreeing with
  `Nim`/`Nimber`; inverses by Itoh–Tsujii on a Frobenius table. Degrees $\le 128$ built in,
  admissible degrees above 128 from `load_nim_degree!` and `research/dynamic_degree/rank_wide.jl`
  (R1 with `BigInt` ranks, byte-identical to R1 at $n = 12, 30, 60$). Products 29–82 ns up to
  degree 128, 0.18 µs at 255, 2.7 µs at 1155; mixed-degree code about 3× faster than with `Any`.
  JET clean on the hot path. Details in `src/dynnim.md`.
- **R5 — The subfield-lattice prior** (approved and done 2026-12-15): SRM over the divisor
  lattice of $n = 12, 16$ against a fixed class, polynomial targets with coefficients in an
  unknown subfield and $\mathbb{F}_{2^d}$-linear layers; noiseless. The counting prediction holds:
  $\lceil dN/n\rceil$ samples instead of $N$ (30 of 33 configurations exactly, 3 one more), about
  $n/d$ instead of $n$ for layers, and SRM matches the oracle that knows $d$. Code
  `research/finite_learning/SubfieldLattice.jl`, `r5_experiment.jl`; results in
  [[Learning as decoding]] ("Results of R5").
- **R6 — The Cartesian difference structure in Lean** (approved and done 2026-12-15):
  `lean/FiniteFields/DifferenceCategory.lean`, no `sorry`, standard axioms only: Cartesian left
  additive and Cartesian difference categories (Alvarez-Picallo–Lemay, Sections 2.1, 4.1, 4.2),
  the instance for abelian groups and arbitrary functions (their Proposition 5.3), linear maps =
  additive maps, and for a finite field the trace pairing on $K^k$: nondegenerate, unique
  adjoints, a dagger (involutive, contravariant, unital). Note
  [[Functions over a finite field form a Cartesian difference category]].
- **R4 — The large-field experiment** (approved 2026-12-15: "Approve R4"; done 2026-12-15):
  algebraic learner over $\mathbb{F}_{2^n}$ vs. over $\mathbb{F}_2$ on bits vs. RDA vs. a small
  network, $n = 8, 16$, $k = 1, 2, 4$, affine and quadratic targets, 0 and 10 % noise; code and
  data in `research/finite_learning/` (Julia, on FiniteFieldArithmetic.jl), results in
  [[Learning as decoding]] ("Results of R4").
  Conjecture supported (counting-bound gap on clean data, qualitative gap under noise).
- **J1a — Table strategies for small polynomial-basis fields** (approved with J1a; done
  2026-11-22): `MulTable()` (product and inverse tables, degree ≤ 8) and `LogTable()` (logarithms
  to the least primitive element, $\alpha_n = x$ for Conway fields, degree ≤ 16) for
  `PolyElement`; the defaults of `*` and `inv` up to degree 16 (products 3–10×, inverses 10–50×
  faster; `nim_field(n)`, $n \le 16$, uses them too). `log_generator(F)`. Details and
  measurements in `src/polyfield.md`, "Table strategies".
- **R3 — Tower digits = binary digits, DiMuro's Lemma 1.1** (approved and done 2026-11-21, rechecked locally 2026-12-28):
  `lean/FiniteFields/NimberTower.lean`, no `sorry`. Under `IsTower` (each generator ${*}2^{a_j}$ a
  ring with `X ^ u_j ≤ leastNoRoots`, above the tower below) a tower monomial is one binary digit
  (`mono_eq`, via CombinatorialGames' `IsRing.pow_mul_eq`), the exponent is strictly increasing in
  the lexicographic tower-digit order, and echelon bases computed with tower digits give an
  order-preserving rank (`elem_lt_of_rank_lt`). Not part of R3 (not approved): proving `IsTower`
  for the concrete generators (DiMuro Thm 3.1, Lenstra's $\alpha_u$, `leastNoRoots_omega0`).
  The ancestry merge records the independent proof in `6153440`. The active declarations
  are in `NimberTower.lean`.
- **J1a — Pseudo-Conway fields from On_2** (maintainer 2026-11-21: "Go with option B";
  [[ADR-0006 Pseudo-Conway polynomials from On2]]; done 2026-11-22): `pseudo_conway_field(n)`
  for the 15 degrees missing from Lübeck's table. $x$ is primitive and its norms are the Conway
  generators of the subfields. Embeddings and the isomorphism with `nim_field(n)` work as for
  Conway fields. Data `src/pseudo_conway_table.jl` from `research/nimber_closure/pseudo_conway.jl`.
- **J1a — Conway → Conway embeddings by byte tables** (maintainer 2026-11-21: "wire Conway →
  Conway through On_2!"; done 2026-11-21): $\psi_n^{-1} \circ$ (inclusion of $\mathbf{On}_2$)
  $\circ\, \psi_m$; the Horner embedding kept as `embed_horner`, the test reference. Timings in
  `src/polyfield.md`.
- **J10 — `embed` between the rank-encoded and the Conway fields** (approved 2026-11-21: "Yes, go
  ahead with the J10 embed!"; done 2026-11-21): the isomorphisms `conway_field(n)` ≅
  `nim_field(n)` for all 113 table degrees, $\alpha_n \mapsto$ the compatible root of least rank
  (extends the nimber convention, equal to it for $2^k$); data `src/nim_conway_roots.jl` from
  `research/nimber_closure/conway_roots.jl`; byte tables. Details in `src/nimfield.md`,
  "Conway fields".
- **J10 — Rank-encoded $\mathbb{F}_{2^n}$ for every $n \le 128$** (approved and done 2026-11-21):
  `nim_field(n)` (`Nimber` for $2^k$, `Nim{n, T}` otherwise), products via the internal polynomial
  basis, `embed` by the inclusions of $\mathbf{On}_2$, `==`/`hash`/promotion across all degrees,
  `minimal_degree`/`reduce_field` (J9b for the default). Products 3.6–58 ns. Details in
  `src/nimfield.md`.
- **R2 — The rank encoding is order-preserving** (approved and done 2026-11-21): proof written out
  ([[Rank encoding is order-preserving]]); formalized in Lean without `sorry`, on
  CombinatorialGames' `Nimber` (`lean/FiniteFields/RankEncoding.lean`,
  `lean/FiniteFields/NimberDigits.lean`, `nimSum_lt_of_rank_lt`), with binary digits; the link to
  the tower digits of R1 is R3.
- **R1 — Canonical extension of the nimbers, step 2** (approved and done 2026-11-21): research
  implementation of Conway's $\mathbf{On}_2$ below $\omega^{\omega^\omega}$
  (`research/nimber_closure/`); Lenstra's $\alpha_u$ for every prime $u \le 127$ (13 reproduce
  his table, 17 new); the rank-encoding data for every $n \le 128$; all checks pass. ADR-0005
  accepted. Details in [[Canonical extension of the nimbers]], "Results of R1".
- **J3 — Inversion strategies** (approved and done 2026-11-21): `InvStrategy` with `Fermat()`,
  `ItohTsujii()` (Frobenius powers as byte tables, compile-time per field), `Euclid()` (no wider
  type needed, so also at degree 128; for nimbers from GF(2^16) up through the `CLMul` basis),
  for nimbers and polynomial bases alike. `ItohTsujii` is the default `inv` for polynomial
  bases (2–3× Euclid: 81 ns at degree 64, 340 ns GHASH); the nimber defaults (norm recursion)
  stay, faster than all three. Details in `src/inversion.md`.
- **J1a, first part — polynomial-basis and Conway fields** (approved 2026-11-21, done
  2026-11-21): `PolyElement{N, T, F}` ($\mathbb{F}_2[x]/(x^N + F)$, $N \le 128$, smallest
  `UInt`), `poly_field(n, low)` (Rabin's test), `conway_field(n)` for the 113 degrees $\le 128$
  of Lübeck's table (`src/conway_table.jl`; all entries checked irreducible and compatible,
  primitive up to 64, least up to 16), `GF256_AES`, `GF2_128_GHASH`; products by carry-less
  multiplication and Barrett reduction (2.5–3 ns up to degree 64, 9 ns above), inverses by
  extended Euclid (Fermat at 128); `embed` between Conway fields and, for $2^k \le 64$, between
  Conway and nimber fields, by a compatible choice of roots (the smaller of two at each level,
  to be confirmed by the maintainer). Details and measurements in `src/polyfield.md`.
- **J9 — Smallest field of an element, nimbers** (approved and done 2026-11-20):
  `minimal_level(x)`, `minimal_degree(x)` $= [\mathbb{F}_2(x) : \mathbb{F}_2]$ and
  `reduce_field(x)`, from the bit length (every subfield of $\mathbb{F}_{2^{2^K}}$ is a nimber
  level). `minimal_level` 0.1–0.6 ns, `@stable`; `reduce_field` type-unstable by the maintainer's
  choice, 3.5–4.7 ns with one branch per level (180–205 ns when the type was built at runtime).
  Tested against the Frobenius oracle ($x^{2^d} = x$) on all of GF(2) … GF(2^16) and random
  elements above. Details in `src/subfield.md`; other representations: J9b.
- **J0 — `FiniteFieldArithmetic.jl` skeleton** (2026-11-19): tests first, Aqua, JET, DispatchDoctor,
  `bench/` suite and profile script, implementation notes; CI tests Julia `1` and `min`.
- **J1 — nimber fields GF(2) … GF(2^128)** (2026-11-19): `Nimber{0..7}` in the smallest fitting
  `UInt`; strategies `Recursive`, `MulTable` (default), `LogTable` sharing one recursion;
  measurements in `src/nimber.md`.
- **J2a — faster large nimber levels** (2026-11-19): `LogTable16` (GF(2^16) log/exp tables as
  the recursion base) and `CLMul` (polynomial basis with `PCLMULQDQ`, change of basis by byte
  tables); `CLMul` is the default for GF(2^128) (about 1.5 times faster than `MulTable`); details
  and measurements in `src/nimber_fast.md`, open question FF-P1.
- **J2b — A separate default for `inv`** (2026-11-20): `default_inv_strategy(F)` behind `inv`
  and `/`; `LogTable16` at GF(2^16) (2.7× throughput, less latency) and GF(2^32) (1.4–1.9×
  throughput, 20–50% more latency: chosen for throughput, confirmed by the maintainer 2026-11-20), as `*`
  elsewhere. `inv latency` benchmarks added. Details in `src/nimber_fast.md`, "Default for inv".
- **FF-P2 — `CLMulMatMul` for matrix × vector** (approved and done 2026-11-20): a column-wise
  path reading $A$ in storage order without transposing it, for a vector when $A \ge$ 512 KiB
  and two columns when $A \ge$ 4 MiB with $m, p \ge 256$ (`clmul_by_columns`, from
  `bench/matvec.jl sizes`). $1024 \times 1024$ times a vector 4.7–8.6× faster (GF(2^128): 70 →
  14.9 ns per multiply-add). Details in `src/bulk.md`, "Matrix × vector".
- **J8b — Why inlining both `LazyMulBy` branches slowed the loop** (2026-11-20): LLVM's loop
  unswitching cost multiplier grows with the loops in a method, so with both loops inlined the
  scalar loop kept a per-element broadcast index `select` (8–10% at GF(2^16)); confirmed with
  `--enable-unswitch-cost-multiplier=false`. The function barrier stays. `bench/constmul_inline.jl`;
  `src/bulk.md`.
- **J8g — `BitslicedMatMul` as the default by size** (approved and done 2026-11-20):
  `default_matmul_strategy(F)` is `BySizeMatMul(previous default, BitslicedMatMul(), t)`, the
  bitsliced product when every dimension is at least `t = bitsliced_threshold(F)`: 48 (GF(2),
  GF(4)), 64, 96, 192, 256, 512 (GF(2^64)), 384 (GF(2^128)), from `bench/matmul_threshold.jl`;
  rectangular shapes checked. Details in `src/bitsliced_matmul.md`, "Default by size". Found on
  the way: FF-P2 (`CLMulMatMul` slow for matrix × vector).
- **J8b, bitsliced matrix product and bitsliced vectors at every level** (2026-11-20):
  `BitslicedMatMul` (the nimber recursion on bit matrices, $3^K$ GF(2) products by the Four
  Russians), 48–170× faster at GF(2) … GF(256) and 2–13× above from 1024 × 1024; the
  default from a size per field since J8g. `BitslicedVector` at GF(2^64) and GF(2^128) (top
  recursion levels through a scratch buffer): 7.1× and 5.6× the scalar product. Details in
  `src/bitsliced_matmul.md` and `src/bulk.md`.
- **J8b, cache blocking — measured, not adopted** (2026-11-20): `bench/matmul_sizes.jl` (64 …
  2048): no slowdown with size on the development VM (260 MiB L3); a blocked `CLMulMatMul` with
  register tiles (1×1 … 4×2) at best tied the plain loop, which is bound by `PCLMULQDQ`
  throughput. Reverted; the code is in git (`79a7ab8`, `20b8cba`). A larger-size test added.
  Details in `src/bulk.md`, "Larger sizes and cache blocking".
- **J8b, first part — `BitslicedVector` packing by bit-matrix transposes** (2026-11-20):
  delta swaps on tuples of $n$ words (`transpose64!` for the full $64 \times 64$ case); pack
  0.09–1.4 ns and unpack 0.10–0.83 ns per element, 3.8–7.1 times faster from GF(16) up
  (`bench/pack.jl`). Details in `src/bulk.md`, "Packing by bit-matrix transposes".
- **J8 — Bulk and array operations** (2026-11-19): fast `rand!` for arrays, broadcasting (tested,
  no code needed), `MulBy` (multiplication by a constant as byte tables), matrix products
  (`ScalarMatMul`, `TableMatMul`, `CLMulMatMul` with one reduction per entry; default
  `CLMulMatMul` from GF(2^16), 3.5 ns per multiply-add at GF(2^128) against 79), `*` and
  `LinearAlgebra.mul!`, `BitslicedVector` up to GF(2^32); `isbits` element types, GPU not tested.
  Details and measurements in `src/bulk.md`.
- **J8c — Strategies for `c .* a`** (2026-11-20): `c .* a`, `a .* c` and `c * a` go through
  `default_constmul_strategy` (`ScalarConstMul`, the default; `EagerMulBy`; `LazyMulBy(t)` with
  a measured `mulby_threshold`: 768 / 192 / 256 / 512 at GF(2^16) … GF(2^128), 256 at GF(256));
  `bench/constmul.jl`; measurements and proposal in `src/bulk.md`. The default is unchanged.
- **J8d — Lazy tables as the default for `c .* a`** (2026-11-20): `LazyMulBy(F)` is the default
  from GF(2^16) up, `ScalarConstMul` at GF(256) and below; `EagerMulBy` removed. `LazyMulBy` is a
  broadcast style (`ConstMulStyle`) decided once at materialisation by the result's length, which
  removed the 19–27% slowdown below the threshold at GF(2^16). Details in `src/bulk.md`.
- **J8e — Lazy tables at GF(256) and below too** (2026-11-20): `LazyMulBy(F)` is the default for
  every field; threshold 96 at GF(2) … GF(256) (measured, `bench/constmul.jl small`); on long
  arrays 1.6–2.3× faster in `out .= c .* a`, 1.3–1.4× fused. Details in `src/bulk.md`.
- **T4a — CI** (2026-11-19): path-filtered `lean.yml` and `julia.yml`, and `full-ci.yml` (all
  components plus a Quartz build) on the `full-ci` branch. Not yet run on GitHub.
- **T6 — Move to MathStruct** (2026-11-19): repository transferred by the maintainer; `baseUrl`
  `mathstruct.org/FiniteFields`, footer link updated.
- **T5 — `flake.lock` and `lean/lake-manifest.json` committed** (2026-11-19).
- **FF-001 — Prime-field starter** (2026-11): Lean smoke test of mathlib's `ZMod` field instance.
  Its Julia half was removed on 2026-11-19 (implemented without the maintainer's go).
