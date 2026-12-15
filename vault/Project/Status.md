#overview

> Handoff for the next session: where the work stands, what is next, and what is open. A session
> that starts reads it after `AGENTS.md`; a session that ends updates it. Replace stale text
> rather than appending; history belongs in git.

**Last updated:** 2026-12-15 (R3, tower digits = binary digits in Lean; committed on the
session branch `claude/compassionate-dijkstra-7tnxo3`, not pushed). Before that the same day: J11,
R5, R6 built; finite learning theory, PR #10 `vibe/finite-learning-theory`, merged into `main` at
the maintainer's request. Working branch per `AGENTS.md`: **`dev-danielb`**.

## Stage

Implementation of approved items. Approved and done so far: J0, the nimber fields GF(2) …
GF(2^128), J2a, J8 (maintainer, 2026-11-19: "please implement J8!"), J8c (2026-11-19: "I
kinda want all three"), J8d (2026-11-20: "go with your J8d proposal, fix the GF(2^16)
slowdown first"), J8e (2026-11-20: "Switch to the tables"), J2b, the default for `inv`
(2026-11-20: "Please implement the next item!", taken as approval of item 1 of the then "Next"
list), **J8b** (2026-11-20: "Please implement the next item!" again, taken the same way;
packing, cache blocking measured, bitsliced matrix product and vectors done, the rest open) and
**J8g** (2026-11-20: "yes. once you benchmarked it somewhat it should become the default by
matrix size!"), **FF-P2** (2026-11-20: "Go ahead with it!"), **J9** (2026-11-20: asked "What
is the next item? Please implement!", then chose J9 when asked which) and **J1a** (2026-11-21:
"Please implement the next item!", then chose J1a, Conway fields, when asked which) and **J3**
(2026-11-21: "Why is J3 not approved? I would say I approve it!"), **ADR-0005 and R1**
(2026-11-21: "Approve ADR-0005 and R1, go ahead with step 2"), **J10 and R2** (2026-11-21:
"J10 & R2 approved!"), **R3** (2026-11-21: "lean proof approved!"; done
2026-12-15), **R4** (2026-12-15: "Approve R4"), **J11, R5 and R6** (2026-12-15:
"Build all of these!", after ADR-0006 was accepted), and the Lean connection to CombinatorialGames' `Nimber` (2026-11-21: "I'd
say approved. If the proof is not in mathlib but some other lean library use it!"). Ask before
starting a backlog section the maintainer has not approved.

## Done last

- **R3, tower digits = binary digits in Lean** (maintainer 2026-12-15: "Do R3 then!").
  `lean/FiniteFields/TowerDigits.lean` (no `sorry`; `#print axioms`: `propext`,
  `Classical.choice`, `Quot.sound`; full `lake build` passes). Every tower digit
  $g_k^{e_k} \cdots g_1^{e_1} {*}2^c$ is the single power of two
  ${*}2^{a_k e_k + \dots + a_1 e_1 + c}$ (`pow_mul_two_opow`, from CombinatorialGames'
  `IsRing.pow_mul_eq`; nested through `DigitSystem.extend`/`Realizes.extend`), with the exponent
  strictly increasing in the tower order. Hence the ordinal order is colex on tower digits
  (`Realizes.sum_lt_sum_iff`) and ranks from an echelon basis in tower digits, as R1 computes
  them, are order-preserving (`Realizes.nimSum_lt_of_rank_lt`). Note
  [[Rank encoding is order-preserving]], new section "Step 1 in Lean: tower digits are binary
  digits". **Hypotheses, not proved:** for each generator, ring of the form ${*}2^a$,
  $X^u \le$ `leastNoRoots`, and $g_{j-1}^{u_{j-1}} \le g_j$; for R1's towers that is DiMuro
  Thm 3.1/Lenstra, and CombinatorialGames still has `IsRing.two_two_pow` and $\omega^3 = 2$ as
  `proof_wanted`, so no concrete tower is instantiated (proposed as R3b, not approved).
  Not checked: CI (`lean.yml`); the Quartz rendering of the note.

- **J11, R5, R6 built** (maintainer 2026-12-15: "Build all of these!", meaning the three
  unapproved items of the finite-learning program).
  - **J11, `DynNim{W}`** (`src/dynnim.jl`, note `src/dynnim.md`, tests `test/dynnim.jl`,
    benchmark `bench/dynnim.jl`), as decided in [[ADR-0006 A dynamic-degree element type for On2]]
    (now marked implemented). One concrete type for every $\mathbb{F}_{2^d} \subset \mathbf{On}_2$,
    $d \le 64W$; mixed degrees in the field of the lcm; `reduce_degree` type-stable;
    `==`/`hash` agree with `Nim`/`Nimber`. Degrees above 128 from `load_nim_degree!` and the new
    `research/dynamic_degree/rank_wide.jl` (R1 with `BigInt` ranks: byte-identical to R1 at
    $n = 12, 30, 60$; above 128 field laws, inclusions as ring homomorphisms, and
    $\mathbb{F}_{2^{128}} \subset \mathbb{F}_{2^{384}}$ = identity on ranks checked for 130, 135,
    255, 384, 1155). Measured: products 29–82 ns up to degree 128 (static: 1.7–53), 0.18 µs at
    255, 2.7 µs at 1155; mixed-degree code about 3× faster than static types in a `Vector{Any}`.
    `Pkg.test()` passes, JET clean on the hot path (the one-time preparation runs through
    `invokelatest`).
  - **R5, the subfield-lattice prior** (`research/finite_learning/SubfieldLattice.jl`,
    `test_r5.jl`, `r5_experiment.jl`, results `results/r5_summary.md`, `r5_rates.csv`), note
    [[Learning as decoding]], "Results of R5": on $n = 12, 16$, noiseless, SRM over the divisor
    lattice needs $\lceil dN/n \rceil$ samples against $N$ for the fixed class (exact in 30 of 33
    configurations, one more in 3), about $n/d$ against $n$ for $\mathbb{F}_{2^d}$-linear layers,
    and matches the oracle that knows $d$. Not done: noise, near-subfield targets (proposed as R5b).
  - **R6, Lean** (`lean/FiniteFields/DifferenceCategory.lean`, no `sorry`, standard axioms;
    `lake build` passes), note [[Functions over a finite field form a Cartesian difference category]]:
    the definitions (Alvarez-Picallo–Lemay, Sections 2.1, 4.1, 4.2), their Proposition 5.3 as an
    instance, linear maps = additive maps, and the trace pairing on $K^k$ as a dagger on the
    additive maps. Found but not used: `google-deepmind/formal-papers-2020` formalizes the same
    paper (open question below).
  - Not checked: CI; profiles of `DynNim`; thread contention; R5 under noise.

- **ADR-0006** for J11 (written and accepted 2026-12-15): `DynNim{W}`, admissible degrees with
  odd primes $\le 127$ and 2-part $\le 128$, data above 128 generated on request; its cost
  estimates are now compared with the measurements in its *Implemented* section.

- **R4, the large-field experiment** (approved 2026-12-15: "Approve R4"; ported to Julia the same
  day at the maintainer's request). `research/finite_learning/` is a Julia environment:
  `FiniteLearning.jl` (Gaussian elimination/RANSAC generic over any field of the package and
  bit-packed over GF(2), reverse derivative ascent, an MLP), `test_r4.jl` (written first, passes,
  JET clean), `r4_experiment.jl` (2 112 runs, about 14 min), `bench_solve.jl`. Result in
  [[Learning as decoding]], "Results of R4": the field learner is exact at the first grid point
  $\ge N$, the bit learner needs about $N_2$ (up to 128× more); with 10 % noise the field learner
  is exact everywhere by $m = 32$, the bit learner fails on 5 of 6 quadratic targets; RDA and the
  untuned network fail almost everywhere. The first Python run (commit `3e751b5`, removed) gave
  the same conclusions. `Pkg.test()` of FiniteFieldArithmetic passes (2 622 552 checks).
  Not checked: tuned generic learners; non-minimal RANSAC; $n = 32$; CI.

- **Finite learning theory, research notes** (maintainer 2026-12-15: "I wanna explore whether there
  is a realistic finite learning theory", then "Fix and add note"). Revised the two notes of PR #10
  ([[Subfield-guided learning]], [[Backprop over finite fields]]) and added
  [[Learning as decoding]]. Fixed: all four arXiv author attributions (checked against the arXiv
  records); $\sigma = \operatorname{inv}\circ\operatorname{reduce}$ is plain inversion; the
  learner had no task (constant networks solve it); span rank is not the degree; the
  differential-category axioms *do* hold on polynomial syntax over any ring (Cockett et al.
  Example 5.2), the obstruction is syntax vs. functions (inversion $x^{q-2}$ has formal derivative
  0); $\mathbb{F}_2[x^2]$ is not additive; mixed partials commute (`MvPolynomial.pderiv_comm`).
  Functions over $\mathbb{F}_{2^n}$ form a Cartesian difference category (Alvarez-Picallo–Lemay,
  Prop. 5.3) whose linear maps are the $\mathbb{F}_2$-linear maps. Checks:
  `research/finite_learning/checks.py` (passes, 3 s). Proposed then: R4–R6 (R4 since approved and done).
  Not checked: the literature listed as "not read" in [[Learning as decoding]] (Schwartz–Zippel,
  Berlekamp–Welch, Guruswami–Sudan, Kearns, BKW: no theorem numbers); the Quartz build of the
  notes.

- **R2 on CombinatorialGames' `Nimber`** (`lean/FiniteFields/NimberDigits.lean`): binary digits of
  ordinals; nim-addition = symmetric difference of digits, ordinal order = colex of digits, and the
  rank encoding is order-preserving for any reduced echelon family of nimbers
  (`nimSum_lt_of_rank_lt`); no `sorry`, standard axioms only, `lake build` passes. New Lean
  dependency CombinatorialGames `061f2c9` (last commit on v4.36.0; builds against our mathlib tag).
  Policy recorded: other Lean libraries before own definitions (`AGENTS.md`, `Lean and mathlib`).
  Not formalized: tower digits = binary digits (DiMuro Lemma 1.1); existence of echelon bases.
  Not verified: the Lean CI run (`lean.yml`) with the new dependency.

- **J10: `nim_field(n)` for every $n \le 128$** (`src/nimfield.jl`, note `src/nimfield.md`, data
  `src/nim_data.jl` generated from R1, tests `test/nimfield.jl`, benchmark `bench/nimfield.jl`):
  `Nimber` for $n = 2^k$, `Nim{n, T}` otherwise, elements stored as ranks; products 3.6–58 ns
  (Conway + three byte-table maps); `embed`, `==`, `hash`, promotion across all degrees through
  $\mathbf{On}_2$; `minimal_degree`/`reduce_field`. Verified: `Pkg.test()` passes (2 622 552 checks,
  Aqua, JET), including agreement with the R1 data for every degree.
- **R2: the order-preservation proof** ([[Rank encoding is order-preserving]]) and its combinatorial
  step in Lean (`lean/FiniteFields/RankEncoding.lean`, no `sorry`; `lake build` passes). Not
  formalized: the digit structure of $\mathbf{On}_2$ (DiMuro Lemma 1.1).
- **Not verified:** CI (`lean.yml`, `julia.yml`, Full CI), other Julia versions; the jldoctests.

- **R1 and ADR-0005: the rank encoding of every $\mathbb{F}_{2^n} \subset \mathbf{On}_2$**
  ([[ADR-0005 Rank encoding of GF(2^n) in Conway's On2]], accepted; results in
  [[Canonical extension of the nimbers]], "Results of R1"; code and data in
  `research/nimber_closure/`). Lenstra's $\alpha_u$ computed for every prime $u \le 127$
  (the 13 of his table reproduced from scratch, 17 new, e.g. $\alpha_{47} = \chi_{23} + 1$,
  $\alpha_{107} = \chi_{53} + 1$); rank-encoding data (internal generator, minimal polynomial,
  change of basis, all inclusions) for $n = 1 \dots 128$ ($n = 107$, tower degree 884 676, took an hour). Checks pass: Lenstra's table, base-field
  independence, irreducibility, rank = nimber for $n = 2^k$, inclusions are compatible ring
  homomorphisms, and rank = ordinal position by brute force for 13 small fields.
  Not done: the order-preservation proof is a sketch (R2); no library type yet (J10); nothing in
  Lean. The package itself is unchanged.

- **Research: a canonical extension of the nimbers to every $\mathbb{F}_{2^n}$** (maintainer
  2026-11-21: rejected StandardFF for its pseudo-random choices, asked for a canonical structure;
  "Do that!"). Note [[Canonical extension of the nimbers]], scripts in
  `research/nimber_closure/`. Result: Conway's $\mathbf{On}_2$ below $\omega^{\omega^\omega}$
  (DiMuro, arXiv:1108.0962, after Lenstra 1977); Lenstra's table of $\alpha_u$ ($u \le 43$)
  verified with our nimber arithmetic; only $\mathbb{F}_{2^{2^k}}$ are initial segments, but
  the **rank of an element in ordinal order** is a canonical, linear $n$-bit encoding equal to
  the nimber value for $n = 2^k$. Needed and unknown: the excesses for the 17 primes 47 … 127.
  Nothing in the library changed.

- **J3, inversion strategies** (`src/inversion.jl`, note `src/inversion.md`, tests
  `test/inversion.jl`, benchmark `bench/inversion.jl`): `Fermat()`, `ItohTsujii()` (Frobenius
  powers as byte tables built per field at compile time, an unrolled `@generated` chain),
  `Euclid()` (first step removes $x^n$, so no wider type and also degree 128; nimbers through
  the `CLMul` basis from GF(2^16) up). Default `inv` for polynomial bases is now `ItohTsujii`
  (2–3× Euclid; GHASH 3.1 µs → 340 ns); nimber defaults unchanged (faster than all three).
  Verified: `Pkg.test()` passes, JET `@test_opt` on all strategies. Not verified: CI, other Julia
  versions; the two explanations of the timings in the note are labelled unprofiled.

- **J1a, first part: polynomial-basis and Conway fields** (`src/polyfield.jl`, note
  `src/polyfield.md`, data `src/conway_table.jl`, tests `test/conway.jl`, benchmark
  `bench/polyfield.jl`). `PolyElement{N, T, F}` = $\mathbb{F}_2[x]/(x^N + F)$ for $N \le 128$;
  `poly_field(n, low)`; `conway_field(n)` for the 113 degrees $\le 128$ in Lübeck's table (not
  128); `GF256_AES`, `GF2_128_GHASH`; `embed` between Conway fields ($m \mid n$) and between
  Conway and nimber fields of degree $2^k \le 64$. Products: carry-less multiplication plus
  Barrett reduction (exactness proved in the note). Inverses: extended Euclid (Fermat at 128).
  A small refactor: `PolyBasis(F, α)` in `src/nimber_fast.jl` takes the root.
- **Measured** (`src/polyfield.md`): Conway products 2.5–3 ns up to degree 64, 9 ns above;
  *faster than the nimber defaults from GF(2^32) up* (2.5 vs 18.9 ns at 64; GHASH 8.4 vs 40.5 at
  128), slower below (2.9 vs 0.4 ns at GF(256)). Inverses slow (400 ns at 64, 3 µs GHASH).
  Nimber ↔ Conway 0.2–1.9 ns per element; Conway → Conway 335 ns – 1.5 µs.
- **Verified:** `Pkg.test()` passes (Julia 1.13.1, x86_64-linux), incl. Aqua and JET
  (`@test_opt` on products/inverses of six polynomial fields). Table: every entry irreducible
  and compatible with its divisors, primitive for $n \le 64$, the least such polynomial for
  $n \le 16$ (independent BigInt oracle). Products against the oracle on every Conway field,
  exhaustive up to $n = 10$; FIPS-197 AES vectors.
- **Not verified:** primitivity of the table entries above degree 64 (needs factorisations of
  $2^n - 1$); a GCM test vector for `GF2_128_GHASH` (bit order differs, documented); other Julia
  versions; CI; the jldoctest of `conway_field` (no Documenter run).

Before that: J9 (smallest field of a nimber), FF-P2 (`CLMulMatMul` for matrix × vector), J8b
(inlining `LazyMulBy`), J8g (`BitslicedMatMul` the default by size), the bitsliced matrix
product and vectors at GF(2^64)/GF(2^128).
Earlier: J8b cache blocking (measured, not adopted), J8b packing by bit-matrix transposes, J2b,
J8e and J8d, J8c, J8, J2a, nimber GF(2) … GF(2^128), ADR-0004, `AGENTS.md`, CI, the move to
MathStruct. Details in git and the Backlog's *Done*.

## Next

Within the approved J1a (Backlog, "J1a — Representations, remaining"): byte-table Conway →
Conway embeddings, table strategies for small Conway fields, bulk operations for `PolyElement`
can go ahead. Two parts need a decision first: **pseudo-Conway polynomials** for $n = 128$ and the
other missing degrees (not canonical: which construction?), and **isomorphisms between AES/GHASH
and Conway fields** (one of $n$, or all). Within J8b only ARM `PMULL` and GPU kernels remain
(not doable in this container).

Within the approved J3 (Backlog, "J3 — remaining"): division by Euclid directly, a faster
Euclid, bulk inversion (Montgomery's trick).

Not approved (need the maintainer's go): **J9b** (smallest field for Conway fields; now possible,
J1a exists); **J8f**; a cache-blocked transpose in `CLMulMatMul`; faster small bitsliced products;
**FF-P1**; **J1b** (arbitrary $n$, above 128); linear algebra (V5). Seen earlier, not measured:
in the scalar GF(2^16) `LazyMulBy` loop the size of the global `NIM256_MUL` table is reloaded
every element.

## Decisions in force (maintainer, 2026-11-19)

- Purpose: theory, cryptanalysis, and learners built on finite fields; no cryptographic
  implementations, constant time not a goal.
- Characteristic 2 first; byte-sized fields first ($\mathbb{F}_2$, $\mathbb{F}_{2^8}$ … $\mathbb{F}_{2^{128}}$),
  then arbitrary $n$ (J1b) and $\overline{\mathbb{F}}_2$ (J7).
- Representations: [[ADR-0004 Nimbers as the default representation of GF(2^n)]].
- Strategies: tables and computed variants side by side, the default chosen by benchmark.
- Printing: hexadecimal always; `show` adds the field when it does not fill its storage.
- Layout `julia/FiniteFieldArithmetic.jl/`; `lake-manifest.json` and `flake.lock` committed; CI
  path-filtered plus the `full-ci` branch; mathlib upstreaming case by case; milestones deferred.

## Environment notes

- 2026-11-21: the **FiniteFields** environment now also allows `arxiv.org`, `export.arxiv.org`,
  `www.math.leidenuniv.nl`, `pub.math.leidenuniv.nl`, `en.wikipedia.org`, `oeis.org` (for the
  research note; added in this session). Lenstra, *On the algebraic closure of two* (1977) was
  not found there; his *Nim multiplication* (IHES/M/78/211) is at `pub.math.leidenuniv.nl/~hwl/PUBLICATIONS/1978a/art.pdf`.
- Cloud sessions: use the personal environment **FiniteFields** (allows `release.lean-lang.org`,
  `releases.lean-lang.org`, `cache.mathlib.org`, `pkg.julialang.org`). Start sessions with
  `MathStruct/FiniteFields` as the source; this session still pushes through GitHub's redirect from
  the old `DanielBoigk/FiniteFields` URL.
- No system Julia in the container: `nix develop .#julia -c julia ...` fetches Julia 1.13.1
  (about 30 s). The bench environment uses `[sources]` (Julia ≥ 1.11).
- 2026-12-15: the Default environment refuses `pkg.julialang.org`; this session moved to the
  **FiniteFields** environment (network only) and packages then resolved. An earlier R4 run in
  Python was written because Julia was wrongly assumed unavailable: use the Nix shell.
- On 2026-11-20 the session's network refused `pkg.julialang.org` (registry update failed); tests
  and benchmarks still ran from the packages already in `~/.julia`. A new dependency would need
  the **FiniteFields** environment.

## Open questions for the maintainer

00. **Next:** within the approved J10, faster `minimal_degree`/`hash`, bulk operations for `Nim`,
   and `embed` between `Nim` and the Conway fields remain (Backlog). R3 is done. Not approved:
   **R3b**, Lean proofs of the concrete relations ($\omega^3 = 2$, `IsRing (∗2^2^n)`, Lenstra's
   $\alpha_u$) that R3 takes as hypotheses; J9b for Conway fields. Also open: the CI job
   "Julia min" fails before testing ([[Problems]], FF-P3).
0. **J1a decisions taken provisionally (2026-11-21), please confirm or change:**
   (a) the nimber ↔ Conway isomorphism sends $\alpha_{2^k}$ to the *smaller integer* of the two
   compatible roots ($r_3 =$ `0x61` in GF(256); table in `src/polyfield.md`); (b) no implicit
   promotion or `==` between fields: maps only through `embed`; (c) names `PolyElement`,
   `poly_field`, `conway_field`, `embed`, `GF256_AES`, `GF2_128_GHASH`; (d) the Conway data is
   Lübeck's, taken from the GPL-3 `sagemath/conway-polynomials` mirror (provenance and sha256 in
   `src/conway_table.jl`); the polynomials are mathematical facts, but say if you want the
   licensing checked or a different source; (e) Conway/polynomial-basis products are 4–7× faster
   than the nimber defaults from GF(2^32) up (measurement in `src/polyfield.md`): does that
   change anything in ADR-0004 for bulk work?
1. **Learners on finite fields:** R4, R5, R6 and J11 done (notes in `vault/Research/`; PR #10
   carries them). Open: (a) the follow-ups R5b (noise) and R6b (Lean) and J11's remainder
   (Backlog), not approved; (b) the name `DynNim` is still the working name; (c) **use
   `google-deepmind/formal-papers-2020` (`arxiv/2011.12600`) for the difference-category
   definitions?** AGENTS.md prefers existing libraries; it was found by code search, not read
   (outside this session's repository scope), and would be a new Lean dependency with its own
   toolchain pin, so R6 defines its own small classes for now.
2. **GitHub Pages:** check that the repository's Pages setting serves the `gh-pages` branch.
3. **`main`:** merged on 2026-11-19 at the maintainer's request (fast-forward to `40cd1c2`, J2a).
   That push should run `julia.yml`, `lean.yml` and `pages.yml`; their results could not be
   read from the session (no GitHub API access), so check the Actions tab and the site.
4. **Milestones** (deferred).

## Known issues

- `lake build` warns that `lean/FiniteFields.lean` should start with `module` (mathlib uses the
  module system). Adopt it with the Lean layout (L0).
- Wikilinks use two styles (`[[Decisions/…]]` and `[[Project/Decisions/…]]`); move to by-name links
  with V0.
