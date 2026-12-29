#overview

> Handoff for the next session: where the work stands, what is next, and what is open. A session
> that starts reads it after `AGENTS.md`; a session that ends updates it. Replace stale text
> rather than appending; history belongs in git.

**Last updated:** 2026-12-29, on **`dev-danielb`**. J10 is complete, including bulk
operations for rank-encoded fields. J1a option (c) remains approved at low priority.
The maintainer approved all current items in [[Backlog - Research]] on 2026-12-26,
including the R1 tower proofs, R5b, R6b and R13–R22. R23–R34 were approved on 2026-12-27. R35–R47 were approved on 2026-12-28. R48–R66 were approved on 2026-12-29.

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
"J10 & R2 approved!"), and the Lean connection to CombinatorialGames' `Nimber` (2026-11-21: "I'd
say approved. If the proof is not in mathlib but some other lean library use it!"), **R3**
(2026-11-21: "lean proof approved! Add it to the backlog.", then "Yes, go ahead with R3!"), and the
**J10 `embed` with the Conway fields** (2026-11-21: "Yes, go ahead with the J10 embed!"), Conway →
Conway through On_2 (2026-11-21), **pseudo-Conway fields, option B / ADR-0006** (2026-11-21: "Go
with option B"), the **J1a table strategies for small degrees** (2026-11-22: "Please implement the
next item!", taken as item 1 of the then "Next" list, within the approved J1a), option (c), the
AES/GHASH isomorphisms, approved at low priority, **R4** (2026-12-15: "Approve R4"), and **J11, R5
and R6** (2026-12-15: "Build all of these!", after the dynamic-degree ADR was accepted, then
numbered 0006, now [[ADR-0007 A dynamic-degree element type for On2]]), and the
**subfield-geometry round J12–J16, R7–R12** (2026-12-17: "The round J12–J16 and R7–R12 is
approved, start with J12"; J12 done; J13 2026-12-17: "Start J13"; J14 2026-12-17: "Start J14"; J15 2026-12-17: "Start J15"; J16 2026-12-17: "start J16"; R7 2026-12-17: "Start R7"; R8 2026-12-17: "Start R8"; R9 2026-12-17: "Start R9"; R11 2026-12-17: "Do R11 then!"). Ask before
starting a backlog section the maintainer has not approved.

## Done last
- **R56 — Timing wider partner searches** (2026-12-29). [[Timing wider partner searches for product trees]] found all partners faster than both caps on 12/12 fresh 512-leaf teachers. At 256 leaves the comparison with sixteen split evenly. R37 remains the default.
- **R57 — Reusing candidate buffers** (2026-12-29). [[Reusing candidate buffers for product trees]] preserved all counts in 144 recoveries. Allocation savings were below 0.02%. The filter predicate led the allocation sample.
- **R58 — Filter capture** (2026-12-29). [[Capturing the mixed derivative by value]] cut median paired fallback time by 59.17% at 256 leaves and 48.20% at 512. All 144 recoveries were exact.
- **R59 — Teacher workspace** (2026-12-29). [[Reusing product tree evaluation storage]] cut allocated bytes by over 90% in median paired recovery at both widths. Only fully paired teachers ran faster.
- **R66 — Discovery across tree shapes** (2026-12-29). [[Discovery along a product tree spine]] found 133 certified trees and 119 missing proposals across 252 trials. Every fresh seed kept passing as the spine shortened after its first success.
- **R65 — Larger trees and branching** (2026-12-29). [[Branching and product tree recovery]] found R63 faster on all 24 fallback trees at 512 and 768 leaves. All 12 balanced trees skipped fallback. All 144 runs were exact.
- **R64 — End-to-end timing** (2026-12-29). [[Timing the combined product tree learner]] found R63 faster on all 33 fallback teachers. Median paired time fell 48.55% and allocated bytes fell 68.52%. All 432 recoveries were exact.
- **R63 — Combined learner** (2026-12-29). [[Combining targeted discovery and exact recovery]] recovered 54 fresh trees exactly and saved 62.85% of pooled calls against R37. Prefer R63 for costly queries on these shapes.
- **R62 — Bounded lookahead** (2026-12-29). [[Bounded lookahead for product trees]] improved median direct recovery time on all 24 trees with both evaluators at distances two and four. See [[How to recover a product tree]] for the working methods and runnable example.
- **R61 — Gate order** (2026-12-29). [[Ordering product tree gates by height]] slowed both evaluators on all 24 teachers. Keep the original order and R58 timing baseline.
- **R60 — Counterbalanced timing** (2026-12-29). [[Counterbalancing product tree evaluation order]] reproduced the recovery split in both positions on 24 fresh teachers. Keep the original evaluator as the timing baseline.
- **R55 — Wider partner search** (2026-12-29). [[Wider partner search for product trees]] cut fallback calls by 46.14% from R54 across 82 cases. Use all eligible partners as the next fallback comparison. R37 remains the default.
- **R54 — Partial partner rows** (2026-12-29). [[Partial partner rows for product trees]] preserved R52 moves at cap sixteen and saved 170,158 calls (0.14%). All 82 recovered exactly. R37 remains the default.
- **R53 — Distinct partner labels** (2026-12-29). [[Distinct partner labels for product trees]] closed 6.83% of the gap between four and sixteen partners. R52 at cap sixteen still used fewer calls overall. R37 remains the default.
- **R52 — Several second pivots** (2026-12-29). [[Several second pivots for product trees]] saved 3.62% over R51 at cap 16. All 246 runs recovered the teacher. R37 remains the default.
- **R51 — Two-leaf retargeting** (2026-12-29). [[Two-leaf retargeting for product trees]] saved 1.98% over R50 on 82 exact recoveries.
- **R50 — One-row retargeting** (2026-12-29). [[One-row retargeting for product trees]] saved 8,357,284 calls over R49 with 80 wins and two losses. R37 remains the default.
- **R49 — Short-circuit comparisons** (2026-12-29). [[Short-circuiting product tree comparisons]] saved 31,838,224 calls on 82 exact fallbacks. R37 remains the default.
- **R48 — Deferred leaf pairs** (2026-12-29). [[Deferring silent leaf pairs]] delayed 35 first errors but left all 82 fallbacks and added 153 calls. Keep R37.
- **R47 — Evidence at failed merges** (2026-12-29). [[Evidence at failed product tree merges]] found 82 structural errors. Extra columns exposed 42 locally.
- **R46 — Growing the sample budget** (2026-12-28). [[Growing the sample budget for product trees]] avoided 34 of 116 fallbacks. Keep R37.
- **R45 — Paired attachments** (2026-12-28). [[Paired attachments in product trees]] found 84 fallbacks in 200 intermediate cases. Keep R37.
- **R44 — Mostly nonzero derivatives** (2026-12-28). [[Mostly nonzero derivatives in product trees]] saved 2603 calls on 100 fresh cases.
- **R43 — Cached derivative sparsity** (2026-12-28). [[Derivative sparsity in product trees]] added 860 calls on 100 fresh cases. Keep R37.
- **R42 — Leaf evidence** (2026-12-28). [[Evidence for leaf pairs in product trees]] found fewer retries but higher total calls at both stronger targets. Keep R37.
- **R41 — First merge errors** (2026-12-28). [[First merge errors in product trees]] traced all 148 first-attempt stalls to a non-sibling merge. R37 remains the default.
- **R40 — Selective retries** (2026-12-28). [[Selective retries for product trees]] rescued 17 stalled proposals at 32 and 64 inputs. Keep R37 at 128 and above.
- **R39 — Two initial samples** (2026-12-28). [[Two initial samples for product trees]] saved calls only at 32 inputs in the benchmark. Retain R37 for larger trees.
- **R38 — Discovery reuse** (2026-12-28). [[Reusing discovery observations for product trees]] saved 415 calls across 100 exact recoveries. No savings occurred at 128 inputs or above.
- **R37 — Targeted discovery** (2026-12-28). [[Targeted sampling for product trees]] reduced median calls for random trees at every tested width. Comb results were mixed.
- **R36 — Linear verification benchmark** (2026-12-28). [[Benchmarking linear product tree certificates]] recovered all 100 teachers. Discovery used more calls than verification in every trial.
- **R35 — Linear certification** (2026-12-28). [[Linear certificates for product trees]] proves a 3n−2 query bound.
- **R34 — Certified discovery** (2026-12-28). [[Certifying product tree proposals]] recovered all 100 teachers with fewer calls than R33 in every paired trial.
- Full CI on 656c79a flagged JET union splits. Explicit widths, vector allocation and rank conversion types passed 1,049 standalone JET checks on Julia 1.13.1.
- **R33 — Exact learning benchmark** (2026-12-27). [[Benchmarking exact product tree recovery]] implements R32 and checks all 51,315 nonzero-offset teachers through four inputs.
- **R32 — Nonzero offsets** (2026-12-27). [[Learning product trees with nonzero offsets]] proves exact recovery in expected cubic queries. A deterministic polynomial-time construction remains open.
- **R31 — Worst-case query complexity** (2026-12-27). [[Query lower bounds for product trees]] proves exponential lower bounds for live-point search and exact recovery even with known layout.
- **R30 — Deterministic verification** (2026-12-27). [[Certifying read-once product trees]] proves canonical recovery at a live point and a quadratic candidate check under the tree promise. Blind search has an exponential upper bound.
- **R29 — Unbalanced trees** (2026-12-27). All 1,200 functions matched. Exact layouts matched in 74/600 unrestricted and 600/600 nonzero trials. See [[Recovering unbalanced product trees]].
- **R28 — Adaptive sampling** (2026-12-27). Recovered all 300 fresh functions through 512 inputs with median sample counts 7, 8 and 10. See [[Adaptive sampling for product trees]].
- **R27 — First differences at several inputs** (2026-12-27). Recovered 300/300 functions at 32, 64 and 128 inputs using 24 points. R26 exhausted its retries on 70/100 at 128. See [[Matching product tree derivatives]].
- **R26 — Active sibling discovery** (2026-12-27). Recovered 300/300 functions at 8, 16 and 32 inputs without layout enumeration. Median calls rose from 37 to 628. See [[Finding product tree siblings with chosen inputs]].
- **R25 — Hidden input grouping** (2026-12-27). At 16 rows, 100/100 functions and 99/100 layouts certified. Seed 2535 has three equivalent layouts. See [[Recovering hidden product tree layouts]]. R25 and R24 passed 57 tests.
- **R24 — Eight-input tree** (2026-12-27). Exact counting recovered 100/100 at nine rows, linear lifting at sixteen. See [[Counting eight-input product trees]]. All 35 tests passed.
- **R23 — Tree recovery** (2026-12-27). [[Recovering four-input product trees by rank]] records 40/40 identifiable R22 failures and 100/100 fresh linear recoveries. 4,111 R23 checks passed.
- **R22 — Scaling decision** (2026-12-27). Keep cached coordinate search as
  the speed baseline. Exact enumeration recovered 40/40 GF(4) trees but
  exceeded the time budget. See `research/finite_learning/r22_protocol.md`
  for paired intervals and limits across 1,520 fits.
- **R21 — Progressive subfield training** (2026-12-27). Across 30 paired tree trials,
  progressive training used 29% fewer passes but scored 43.63% versus 47.29%
  for direct training. The adaptive and compression follow-up criterion failed.
  See `research/finite_learning/r21_protocol.md`. Julia 1.13.1 passed 396
  bounds-checked tests including JET. Two runs agreed on models, errors and
  passes across 210 rows. No full CI.
- **R20 — Probabilistic learning and Lenticulum** (2026-12-27). Exact enumeration
  and averaged BP beliefs both reached 100% held-out accuracy on the ten GF(4)
  R16 tree teachers. BP hit its cap on 9/20 independent-label controls. See
  `research/finite_learning/r20_protocol.md` for assumptions, costs and the
  optional Mycelium adapter. Julia 1.13.1 passed 2,615 bounds-checked standalone
  checks including JET and 24 adapter checks. Two runs agreed on predictions'
  aggregate scores and convergence diagnostics. No full CI.
- **R14 — Implicit relation learning** (2026-12-27). Fixed and strict SRM each recovered
  both branches in 220/220 single-branch trials at two distinct inputs. See
  `research/finite_learning/r14_protocol.md`. 524,117 bounds-checked tests passed on Julia 1.13.1.
  Gemini Neon High and Claude Sonnet reviewed the implementation. Excluded abstentions
  from degree matches, fixed the sampler closure and extended diagnostic tests.
  All non-timing outputs reproduced. See [[Problems]] FF-P7 for JET scope. No full CI.
- **J16b — Large FieldPoly products and reduction** (approved 2026-12-27).
  Reuse one byte table per product, division or gcd at row lengths of 192
  (`GF2_64`) and 384 (`GF2_128`). Degree-1024 products measured 5.1× and 2.1×
  faster respectively on znver4. See `src/polynomial.md` and
  `bench/polynomial_large.jl`. All 142 new bounds-checked tests passed on
  Julia 1.13.1. Full suite passed all 6,284,891 checks including Aqua and JET.
  Gemini Neon and Claude Sonnet reviewed the diff and rechecked the known-factor
  gcd test and scalar workspace dispatch fix. No CI.
- **R13 — Active learning** (2026-12-26). Exact enumeration on GF(16) with both
  R10 A target families. See [[Subfield-guided learning#R13 on GF(16)]].
  Julia 1.13.1 passed all 89 focused checks and `test_r6.jl`. No full CI.
  Claude and Gemini advised on a generic example only. Independent code reviews
  remain pending. Daniel requested the local merge on 2026-12-27.
- **J10 — Bulk operations for `Nim`** (2026-12-26). Rank tables for constant products,
  polynomial matrix kernels, and bitsliced vectors. See `src/nimbulk.md`.
  Julia 1.13.1 passed all 6,284,749 checks including Aqua and JET. The 78 focused
  checks also passed after formatting. CI and other Julia versions were not run.
- **J10 — Faster `minimal_degree` and `hash` for `Nim`** (2026-12-26). Byte tables
  test the residual after elimination against subfield embeddings. On random degree-126
  inputs, 44.44 and 55.65 ns per element respectively (Julia 1.13.1, znver4).
  See `src/nimfield.md` and `bench/nim_degree.jl`. Proper subfield hashes still allocate.
  Full Julia suite passed all 6,284,668 checks including Aqua and JET. The comparison
  helper now accepts only its callers’ static field types.
- **J3 — faster Euclid, direct division, and bulk inversion (Montgomery's trick)** (2026-12-23,
  on `dev-danielb`; maintainer: "Implement the next item!", item 1 of the approved "Next" list).
  `src/inversion.jl`, `Nim` specializations in `src/nimfield.jl`, exported `batch_inv`/`batch_inv!`
  in `src/FiniteFieldArithmetic.jl`, updated notes `src/inversion.md` and `src/polyfield.md`,
  tests `test/inversion.jl` and `test/jet.jl`, benchmark `bench/inversion.jl`.
  - **Faster Euclid (`euclid_msb64`, `euclid_msb128`).** Replaced the nested-loop MSB Euclid
    with a single-loop branch-free conditional-swap (`ifelse` on `leading_zeros`, masked shifts,
    irreducibility check outside the loop), running in `UInt64` for $N \le 64$ and 3-phase split
    (`s` in `UInt64` while `min(deg u, deg v) ≥ N - 63`, full `UInt128`, then `u, v` in `UInt64`
    once `< 2^64`) for $65 \le N \le 128$. Speedup 1.6–2.7× over the previous Euclid; on `znver4`
    (Julia 1.13.1), beats `ItohTsujii()` on 11/12 measured `PolyElement` degrees above 16 by
    1.13–2.06× in throughput and 1.15–2.24× in latency (ties within 2.1 % at degree 64 while
    winning latency 96.4 vs 107.4 ns, with zero table memory). **`Euclid()` is now
    `default_inv_strategy` for `PolyElement` above degree 16** (tables remain default $\le 16$,
    nimber defaults unchanged). Also added `inverse(::Euclid, a::Nim)` and replaced
    `Base.power_by_squaring` in `inverse(::Fermat, a)` with a direct loop for JET cleanliness.
  - **Direct division (`divide(s, x, y)` and `/`).** `divide(LogTable(), a, b)` computes
    $a/b$ in one antilog lookup (`Conway 16`: 1.1 vs 2.1 ns). `divide(Euclid(), x, y)` starts
    Euclid at $s_1 = x$ without a separate inverse: unreduced MSB Euclid in `UInt64` ($N \le 32$)
    or `UInt128` ($33 \le N \le 64$) + single Barrett/shift-XOR reduction, and branch-free LSB
    Bernstein–Yang `divsteps` in `UInt128` for $65 \le N \le 128$ (plus sparse-modulus `Nimber`
    and internal-basis `Nim` methods). `Base.:/` uses direct `LogTable` ($9 \le N \le 16$),
    direct `Euclid` ($17 \le N \le 32$, 6–9 % faster than `x * inv(y)`), and `x * inv(y)` above
    32; `Nim` divides directly in its internal polynomial basis, saving two basis conversions.
  - **Bulk inversion (`batch_inv`, `batch_inv!`, `BulkInvStrategy`, `inv.(a)`).** 4-lane
    interleaved Montgomery's trick in L1-resident blocks of 256 elements (0 temp allocations for
    out-of-place `PolyElement`; polynomial-basis 4-lane Montgomery for `GF2_64`, `GF2_128` with
    `PCLMULQDQ`, and `Nim`), hooked into standalone `inv.(a)` / `dst .= inv.(a)` via
    `BulkInvStyle` while keeping fused broadcasts (`a .+ inv.(b)`, `c .* a .+ inv.(b)`) fused
    with 0 allocations. Measured speedups at $L = 4096$: 4.45× (`GF2_64`, 9.8 ns), 3.55×
    (`GF2_128`, 31.0 ns), 2.04–12.44× (`PolyElement` degrees 17–128, down to 9.2 ns at `Conway 64`
    and 23.4 ns at `GHASH 128`), 2.04–6.14× (`Nim` degrees 17–127); never loses at $k \ge 2$.
    Safely handles aliasing (`dst === src`, overlapping views, repeated-index views), non-concrete
    element types, 0-dimensional arrays, and non-`IndexLinear` / offset-indexed arrays.
  - Verified: full `Pkg.test()` passes locally on Julia 1.13.1 (`znver4`), Aqua + JET clean,
    `site/build.sh` clean, and independent read-only Codex (`gpt-6.3-astra`) review approved
    after fixing all findings (overlapping views under `ScalarInv`/below-threshold, abstract/union
    and 0D broadcasts, repeated-index in-place views, doc wording). **Not checked:** CI
    (`julia.yml` / `full-ci`); Julia 1.11; CPUs without `PCLMULQDQ` beyond the software-fallback
    unit tests; non-`znver4` microarchitectures for the `Euclid` vs `ItohTsujii` crossover at
    degree 64.
- **J1a — bulk operations for `PolyElement`** (2026-12-23, on `dev-danielb`; maintainer:
  "Implement the next item!", item 1 of the approved "Next" list). `src/polybulk.jl`, note
  `src/polybulk.md`, tests `test/polybulk.jl`, benchmark `bench/polybulk.jl`, plus shared
  generalizations in `src/nimber_fast.jl`, `src/bulk.jl`, `src/bitsliced_matmul.jl` and
  `@test_opt` checks in `test/jet.jl`.
  - `MulBy(c::PolyElement)` with $256 \times \lceil N/8 \rceil$ byte tables (for $N \le 8$, copies
    from `poly_mul_table`; for $N > 8$, steps $c \cdot x^k \bmod f$ by shifts and conditional XORs
    and fills columns by doubling with zero temporaries). `ConstMulStrategy` hooks for `c .* a`
    / `a .* c` / `c * a`: `ScalarConstMul()` for $N \le 8$ and $N > 96$, `LazyMulBy(P)` for
    $9 \le N \le 96$ with thresholds interpolated from `bench/polybulk.jl` (`64`–`512`). Also
    fixed a mixed-type operand-order bug in `ConstTimes` / `RightMulBy` for right-constant lazy
    broadcasts (`identity.(a) .* c`) across both `Nimber` and `PolyElement` (caught by Codex
    review; regression tests in `test/polybulk.jl` and `test/constmul.jl`).
  - Matrix products (`matmul!`, `LinearAlgebra.mul!`, `*`) for every `PolyElement{N, T, F}`
    ($1 \le N \le 128$): `ScalarMatMul`, `TableMatMul`, direct `CLMulMatMul` (no basis
    conversions, single exact Barrett reduction per entry; column path beat transposed on all 200
    measured `matvec` shapes by up to 14.3× and 135/143 square shapes, so `clmul_by_columns` is
    always `true`), and Boothby–Bradshaw `BitslicedMatMul` (arbitrary-$N$ padded delta-swap
    packing + Karatsuba polynomial multiplication over $\mathbb{F}_2[x]$ on Four-Russians bit
    matrices + in-place linear reduction mod $f$, up to 92× faster than `CLMulMatMul` at $N=1$
    and 30× at $N=8$, $n=512$). `default_matmul_strategy` is `BySizeMatMul(CLMulMatMul(),
    BitslicedMatMul(), bitsliced_threshold(P))` (`32`–`384`, dropping from `384` at $N=64$ to
    `192` at $N=65$ where `CLMul` switches to Karatsuba).
  - Verified: full `Pkg.test()` passes locally on Julia 1.13.1 (`znver4`), Aqua + JET clean,
    `site/build.sh` clean, and two independent read-only Codex (`gpt-6.3-astra`) review passes
    completed. **Not checked:** CI (`julia.yml` / `full-ci`); Julia 1.11; CPUs without
    `PCLMULQDQ` beyond the software-fallback unit tests; rectangular `BitslicedMatMul`
    thresholds; `BitslicedVector` (stays nimber-only).
- **R12 — the two research notes after R7–R11** (2026-12-23, on `dev-danielb`; completes the
  approved round J12–J16, R7–R12). In [[Subfield-guided learning]]: replaced the Galois-orbit
  conjecture with the multiplicative-metric obstruction theorem ($x^{2^n - 1} = 1 \implies |x| = 1$,
  citing `FiniteField.pow_card_sub_one_eq_one`, plus why Frobenius orbits leave $\sim 2^n/n$
  orbits) and added "Alternatives to inversion and their measured outcomes (R12)" covering
  piecewise subfield-identity ($2^{-n/2}$ sparsity), transverse gates (odd vs. even $n/d$ split,
  R8/R11 measurements), and linear extensions with the $N_{F/E}$ readout (R8). In
  [[Learning as decoding]]: added "Results of R10" (all 11 $(n, d)$ thresholds vs. R9 bounds,
  pole-clearing and structured depth-2 inner-zero discontinuity, generic depth-2 0/110 wall,
  runtimes from `r6_summary.md`/`r6_rates.csv`) and answered Open Question 3 with the three-regime
  boundary (polynomials $\to$ Reed–Muller/Reed–Solomon; unmixed one-layer rational maps $\to$
  cleared-denominator linear algebra; depth $\ge 2$ mixed SPN $\to$ denominator blowup and
  key-recovery hardness).
- **Branches reconciled on `dev-danielb`** (2026-12-23): fast-forwarded local `main` to
  `origin/main` (`6215c09`), merged `origin/main` (icosahedrite engine, ADR-0008, R3 ancestry)
  and `origin/dev-danielb` (R14 protocol, R15–R22 plan) into `dev-danielb` while keeping the split
  `vault/Project/Backlog/` layout. Every remote branch except `origin/gh-pages` is now an ancestor
  of `dev-danielb`.
- The site is built with icosahedrite instead of Quartz ([[ADR-0008 Build the site with icosahedrite]];
  maintainer, 2026-12-22).
- **R15–R22 learning plan drafted** (2026-12-22, PR #12): learning from finite changes vs. matched
  baselines, in [[Backlog - Research]]. Approved 2026-12-26.
- [[Backlog]] is the index for the section notes in `vault/Project/Backlog/`.
- Site builds include the Julia Markdown files under `/julia/`, linked from the home page.
  The local build rendered all 16 Julia pages. The serve command stages a snapshot at startup.
- **R10** ran the full grid in `research/finite_learning/r6_experiment.jl` on Julia 1.13.1.
  See `results/r6_summary.md` and `results/r6_rates.csv`. At 256 samples rational SRM recovered
  all 220 setup A targets. Structured depth two gave 22/110 exact, rising to 106/110 with
  the inner-zero prediction rule. Generic depth two gave 0/110. ES used 1024 offspring per fit.
  R9 and R11 review fixes are in [[Backlog - R10 review triage]]. Independent reviewers were quota-limited.
- **R11 — the $(1 + \lambda)$ evolution-strategy baseline** (2026-12-17, on `dev-danielb`;
  maintainer: "Do R11 then!"). `research/finite_learning/EvolutionSearch.jl`: the one-layer model
  $f(x) = \mathrm{act}(Ax + b)$ over the $n(n+1)$ parameter bits, the activations `inv_act` and
  `gate_act` (R8's transverse gate), the losses `mismatch_loss`, `hamming_loss`, `degree_loss`
  (data-free, the obstruction's fitness) and `syndrome_penalty` (R7), combined by `make_fitness`
  ($L_{\text{data}} + \alpha \sum_i w_H(\varphi_d(Ax_i + b))$), the operator `mutate` (per-bit
  flips), `es_search` ($(1 + \lambda)$ ES, `accept = :neutral` or `:strict`), the control
  `random_search`, and `random_structured_layer` ($x \mapsto ax + b$ over $E$). Tests in
  `test_r6.jl` (R11 part), driver `r11_experiment.jl` (164 s, 1632 runs), results
  `results/r11_summary.md` and `results/r11_rates.csv`, written up in
  [[Subfield-guided learning]], "Results of R11". Found: the `minimal_degree` fitness fails in all
  272 runs and is minimised by a constant network; the syndrome regulariser gives no gain at
  $\alpha = 0.1$ (11 and 31 successes against 9 and 34) and ruins the search at $\alpha = 1$
  (1 of 136), structured targets included; success is decided by the activation's algebraic degree
  (gate 32–34 of 136 against inversion 9–20), which the landscape table explains (one wrong
  parameter bit costs inversion 54 % of the random-layer loss at $n = 12$, the gate 11 %); the step
  loss beat the graded Hamming loss for inversion (20 against 9); nothing was solved at $n \ge 8$
  within $2 \cdot 10^5$ evaluations, so the ES is not competitive with R9's solver.
  **Not checked:** CI (`research/` has no CI job); other mutation operators, restarts, crossover,
  adaptive rates; reverse derivative ascent on this parametrisation; depth $\ge 2$; $\alpha$
  between 0.1 and 1; Conway fields and `DynNim`.
- **R9 — rational decoding over the divisor lattice** (2026-12-17, on `dev-danielb`; maintainer:
  "Start R9"). `research/finite_learning/RationalDecoding.jl`: `cleared_solve` (the system
  $y\,Q(x) + P(x) = 0$ over the rank basis of $\mathbb{F}_{2^d}$, scaling fixed by $q_J = 1$ for
  the first consistent $J$ from $r_2$ down, solved with `bit_solve`), `canonical` (J16 `gcd`, $Q$
  monic), `orbit_mass`, `rational_solve(xs, ys, d, r1, r2; poles)` with `poles = :none`,
  `:clear` (solve for $(PQ, Q^2)$, which holds at poles) or `:ransac`, `rational_srm_solve`, and
  the targets `random_rational`, `mobius`. Each answer carries a `certified` flag: Frobenius-orbit
  mass of the regular samples $> r_1 + r_2$ (strict) or $> r_1 + 2r_2$ (with poles) proves
  uniqueness in the class (proof in [[Learning as decoding]], "Rational decoding (R9)", citing
  mathlib's `eq_zero_of_natDegree_lt_card_of_eval_eq_zero'` and `aeval_algHom_apply`). For
  full-orbit samples the strict bound equals the backlog's $\lceil d(r_1 + r_2 + 1)/n \rceil$.
  Tests in `test_r6.jl` (R9 part, whole file 33 s, all pass, Julia 1.13.1): soundness of the
  certificate for every $m$ up to $r_1 + 2r_2 + 1$, pole samples (`:none` fails, `:clear`/`:ransac`
  recover), SRM returns the smallest class, held-out prediction. Ad hoc timings (script not kept):
  16–500 µs per solve at $m = 16$, $(r_1, r_2) = (2, 2)$, `nim_field(12)`/`GF2_16`; R10 measures
  properly. **Order:** the module was drafted before its tests, contrary to "test first".
  **Not checked:** CI (`research/` has no CI job); thresholds between the counting bound and the
  sufficient conditions (R10); noise beyond poles; Conway fields and `DynNim`; depth $\ge 2$.
- **R8 — controlled-degree activations and the norm readout** (2026-12-17, on `dev-danielb`;
  maintainer: "Start R8"). `research/finite_learning/ControlledDegree.jl` (`max_run`,
  `gate_steps`, `gate_power`, `contraction_table`, `random_bitaffine_rank`, `layered`), checks in
  `test_r6.jl` (R8 part), driver `r8_experiment.jl` (8 s), results `results/r8_summary.md`,
  `results/r8_degrees.csv`, written up in [[Subfield-guided learning]], "Results of R8". Found:
  the transverse gate fixes $E$ pointwise and lowers the transverse weight by exactly the number
  of runs of ones of $c$ (every $x$, ten configurations: `nim_field(6)` $d = 2$ trace / $d = 3$
  coordinate, `GF256` $d = 1, 2, 4$, `nim_field(12)` $d = 4, 6$, Conway 6/8 contrast); the
  contraction depends only on $m = n - d$, $\mathbb{E}[w' \mid w] = w(w-1)/m$;
  $\deg\sigma_{\text{trans}}^t = t + 1$ (then 1); in the nimber fields at $d = n/2$ one step also
  strictly lowers the R7 syndrome weight for every $x \notin E$. $\deg N_{F/E} = n/d$ for every
  $d \mid n$ (six fields); $\deg N_{F/E}(Ax + b) = k$ for **every** full-rank $A$ (the backlog
  said "generic"; affine invariance makes it all), $\le \min(k, r)$ at rank $r$. Gate networks
  of depth $t$ on GF256 reach degree 2; 3–4; 4–6; 6–8 vs. 7 for inversion at depth 1.
  `test_r6.jl` passes locally (Julia 1.13.1). Tests written before the driver, after a first
  draft of the helpers. **Not checked:** CI (`research/` has no CI job); other gate maps $g$;
  $n > 12$; `DynNim`; uniformity of `random_bitaffine_rank` (not claimed).
- **R7 — graded additive distances vs. inversion scrambling** (2026-12-17, on `dev-danielb`;
  maintainer: "Start R7"). `research/finite_learning/GradedDistance.jl` (exhaustive helpers, an
  `F_2`-affine map type, the exact correlation formula), checks in `test_r6.jl` (the file name the
  task list asked for; the naming question below is still open), driver `r7_experiment.jl`
  (12 s), results `results/r7_summary.md`, `results/r7_correlations.csv`, written up in
  [[Subfield-guided learning]], "Results of R7". Found: $\ker\varphi_d = \mathbb{F}_{2^d}$ in
  all six fields (`nim_field(6)`, GF256, `nim_field(12)`, Conway 6/8/12). In the rank encoding
  $w_d$ takes exactly $0..n-d$ ($W$ a coordinate subspace), except $d = 3$, where it runs to
  $n-d+1$. Conway fields overshoot and have gaps. $\ell_j$ separates the GF256 chain. The
  **claim "the slope survives $Ax+b$, inversion destroys it" is refuted as stated**: for any
  $\mathbb{F}_2$-affine bijection the neighbour correlation has a closed form (proved in the note,
  checked to $10^{-10}$), with mean $-1/(2^n-1)$ over random layers. So a generic layer already
  destroys the slope, and inversion after one cannot be told apart from a random permutation.
  The slope survives only near-structured layers (identity: 0.29–0.83; $a \in E^\times$: partly).
  `test_r6.jl` passes locally (Julia 1.13.1). The tests were written after a first draft of
  `GradedDistance.jl`, not strictly before it. **Not checked:** CI (`research/` has no CI job);
  $n > 12$; `DynNim`; other bases; the explanation of inversion's small residual correlation
  (labelled unproved in the note).

- **J16 — univariate polynomials over a binary field** (2026-12-17, on `dev-danielb`;
  maintainer: "start J16"): exported `FieldPoly{F}`, `coefficients`, `leading_coefficient` and
  `monic` from `FiniteFieldArithmetic.jl`, with methods of `degree` (`-1` for zero), `+`, `-`,
  `*`, `^`, evaluation, `divrem`, `div`, `rem`, `gcd` (monic), `gcdx` and `powermod`
  (`src/polynomial.jl`, note `src/polynomial.md`, tests `test/polynomial.jl`, benchmark
  `bench/polynomial.jl`). The two private gcds (`polyfield.jl`, `nimber_fast.jl`) stay; the tests
  check agreement with both, the note says what replacing them would need (a packed
  `FieldPoly{GF2}`; a strategy parameter for `find_root`). Full `Pkg.test()` passes locally
  (6 218 538 tests, Julia 1.13.1, Aqua and JET included; `test/polynomial.jl` 11 475 of them);
  docstring example checked by hand. **Not checked:** CI; the cofactor degree bounds of `gcdx`
  rest on the tests only (no theorem number cited).
- **J15 — algebraic normal form and Boolean algebraic degree** (2026-12-17, on `dev-danielb`;
  maintainer: "Start J15", in reply to "Keep `c & (c >> 1)` as the gate map and start J15?",
  so J14's gate map stands unless the maintainer says otherwise): exported `anf!`, `anf`, `algebraic_degrees` and `algebraic_degree` from
  `FiniteFieldArithmetic.jl` (`src/anf.jl`, note `src/anf.md`, tests `test/anf.jl`, benchmark
  `bench/anf.jl`). Exhaustive, limited to $n \le 20$. Full `Pkg.test()` passes locally
  (6 206 996 tests, Julia 1.13.1, Aqua and JET included; `test/anf.jl` 1 177 of them); docstring
  examples checked by hand. **Not checked:** CI; no theorem number cited for
  $\deg x^e = \mathrm{wt}(e)$ (the tests back it for every $e$, $n \le 8$); the R8 claim on
  $N_{F/E}(Ax + b)$, which R8 measures.
- **J14 — subfield splittings and the transverse gate** (2026-12-17, on `dev-danielb`;
  maintainer: "Start J14"): exported `SubfieldSplitting(F, d; kind)`, `split_subfield`,
  `splitting_bases`, `transverse_coordinates`, `transverse_weight` and `transverse_gate` from
  `FiniteFieldArithmetic.jl` (`src/splitting.jl`, note `src/splitting.md`, tests
  `test/splitting.jl`, benchmark `bench/splitting.jl`). Complements: $\ker \mathrm{Tr}_{F/E}$ for
  $n/d$ odd, else the non-pivot unit vectors of $E$ (the nimber upper bits; outside the nimbers not
  canonical, pinned example $\mathbb{F}_8 \subset$ `nim_field(6)`). **Decision taken for the
  maintainer to review:** the backlog left $\tilde\sigma$ open; I chose
  $\tilde\sigma(c)_i = c_i c_{i+1}$ (`c & (c >> 1)`) on the transverse coordinates. It is quadratic,
  lowers the transverse weight by at least one per step and fixes $E$; any other map can be
  passed as `g`. Full `Pkg.test()` passes locally (6 205 810 tests, Julia 1.13.1, Aqua and JET
  included; `test/splitting.jl` 1 410 070 of them); docstring examples checked by hand.
  **Not checked:** CI; `DynNim` (not covered); the "unlike inversion" contrast (left to R7/R8);
  the E-module and Galois properties of the nimber and coordinate complements beyond the tested
  pairs.
- **J13 — the Frobenius and additive subfield distances** (2026-12-17, on `dev-danielb`;
  maintainer: "Start J13"): exported `frobenius(x[, k])`, `frobenius_syndrome`,
  `syndrome_weight` and `level_distance` from `FiniteFieldArithmetic.jl` (`src/frobenius.jl`,
  note `src/frobenius.md`, tests `test/frobenius.jl`, benchmark `bench/frobenius.jl`).
  `traceform.jl` and `research/finite_learning/SubfieldLattice.jl` now call `frobenius` instead
  of their own loops. Full `Pkg.test()` passes locally (4 795 700 tests, Julia 1.13.1, Aqua
  and JET included; `test/frobenius.jl` 1 750 105 of them), `research/finite_learning/test_r5.jl`
  passes, the docstring examples checked by hand. **Not checked:** the Lidl–Niederreiter theorem numbers
  (Thm. 2.3, 2.14, cited from memory); CI. The value range $[0, n-d]$ of `syndrome_weight` that
  the R7 task list asks about is **not** claimed: the tests check only $[0, n]$; R7 measures it.
  Approved 2026-12-27 from the measurements: **J13b** (`DynNim` Frobenius powers by cached
  $\sigma^{2^j}$ maps; today linear in $k$, 1 µs for $\sigma^{64}$ at degree 128).
- **J12 — trace and norm** (2026-12-17, on `dev-danielb`): `field_trace`, `field_norm`
  exported from `FiniteFieldArithmetic.jl` (`src/traceform.jl`, note `src/traceform.md`, tests
  `test/trace.jl`, benchmark `bench/traceform.jl`); absolute for every field, relative onto any
  subfield with a standard inclusion, and for `DynNim`. Full `Pkg.test()` passes locally (3 045 560
  tests, Julia 1.13.1, Aqua and JET included). **Full CI** (run 50023919615 on `e85887e`):
  Lean, Julia 1, Julia 1.11 and Quartz all pass. **Not checked:** the Lidl–Niederreiter theorem
  numbers (cited from memory). The names avoid
  `LinearAlgebra.tr`/`norm`; the maintainer may prefer others. Found while doing it:
  `vault/templates/`, named in `AGENTS.md`, does not exist (recorded in [[Problems]]).
- **`main` merged into `dev-danielb`** (2026-12-15, maintainer: "bring main into dev-danielb,
  resolve the conflicts … a consistent branch that has all the work"). The two had diverged:
  `dev-danielb` had J10/J1a work, the CI fix and R3 (2026-11-21/22); `main` had the
  finite-learning work (2026-12-15). Resolved:
  - **Two ADR-0006s.** The pseudo-Conway ADR (accepted 2026-11-21) keeps 0006; the dynamic-degree
    ADR (accepted 2026-12-15) is now **ADR-0007**, renamed with every reference (`src/dynnim.*`,
    tests, benchmark, `research/dynamic_degree/`, `SubfieldLattice.jl`, Backlog, this note); the
    maintainer's quote "Accept ADR-0006" is kept verbatim with a note.
  - **FF-P3** (`main`: the Julia min CI job fails) was already fixed on `dev-danielb` (`acc0d36`):
    marked resolved in [[Problems]].
  - `lean/FiniteFields.lean` imports both `NimberTower` (R3) and `DifferenceCategory` (R6);
    `test/jet.jl` keeps both sets of checks (J10/J1a embeddings and pseudo-Conway, J11 `DynNim`).
  - **R3 branch reconciled on 2026-12-18.** The 11 earlier patches on
    `claude/compassionate-dijkstra-7tnxo3` have equivalents on `main` (`git cherry`).
    The ancestry merge records its independent R3 proof (`6153440`). The active proof in
    `NimberTower.lean` supplies the digit formula, colex order and rank monotonicity,
    plus the concrete `isTower_F4` example.
  - Verified after the merge: `lake build` (no `sorry`, standard axioms), the full `Pkg.test()`
    (2 649 625 tests), `test_r4.jl`, `test_r5.jl`, `checks.py`, all locally. **Full CI** (run
    49635524409 on `cf14f6a`): Lean, Julia 1, Quartz pass; Julia min failed (1.10.0 did not start,
    FF-P4). Then (maintainer: "Just choose a Julia version that works"): 1.10.14 stalls in
    `nimber_large.jl` (FF-P5, open), 1.11 and 1.12 pass all functional tests; their Aqua/JET
    findings fixed (`StaticImages` constructor, `CLMul` polynomial-level method restricted to
    `UInt64`/`UInt128`); **package floor now Julia 1.11**, CI tests `"1"` and `"1.11"`; the test
    runner prints each file's time. **Full CI run 49673349184 on `fcb7f1d`: all jobs pass**, the
    first green Full CI.

- **J11, R5, R6 built** (maintainer 2026-12-15: "Build all of these!", meaning the three
  unapproved items of the finite-learning program).
  - **J11, `DynNim{W}`** (`src/dynnim.jl`, note `src/dynnim.md`, tests `test/dynnim.jl`,
    benchmark `bench/dynnim.jl`), as decided in [[ADR-0007 A dynamic-degree element type for On2]]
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

- **ADR-0007** (then numbered 0006) for J11 (written and accepted 2026-12-15): `DynNim{W}`, admissible degrees with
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

- **J1a: table strategies for small polynomial-basis fields** (2026-11-22; `src/polyfield.jl`,
  note `src/polyfield.md`, "Table strategies"; tests `test/polytables.jl`; benchmark
  `bench/polytables.jl`). `mul`/`inverse` with `MulTable()` (product table indexed by
  `(a << N) | b` and inverse table, degree ≤ 8) and `LogTable()` (logarithms to
  `log_generator(F)`, the least primitive bit pattern: $\alpha_n = x$ for Conway fields, `0x03` for
  AES; degree ≤ 16), built per field at compile time from the carry-less product. Defaults by
  degree: `MulTable` ≤ 8, `LogTable` 9–16, `CLMul`/`ItohTsujii` above. Measured (one run):
  products 0.3–1.2 ns against 2.6–3.7 for `CLMul`, inverses 0.3–0.8 ns against 3–34 for
  Itoh–Tsujii; Conway GF(256) now level with nimber GF(256). `nim_field(n)`, $n \le 16$, uses the
  tables through its internal basis (not benchmarked separately). Verified: full `Pkg.test()`
  passes (2 636 393 tests, Aqua, JET incl. `@test_opt` on the new paths); tables exhaustive against
  `CLMul`/`Euclid` up to degree 8 and on all inverses of Conway GF(2^16). Not verified: CI, Julia
  1.10; the cache explanations of two latencies in the note are unprofiled.

- **Pseudo-Conway fields from On_2** ([[ADR-0006 Pseudo-Conway polynomials from On2]], 2026-11-22):
  `pseudo_conway_field(n)`, `pseudo_conway_degrees()`, `is_pseudo_conway` for the 15 degrees
  missing from Lübeck's table (93 … 128). In GF(2^n) ⊂ On_2: β is the least-rank primitive
  element, $\rho_n = \beta^k$ with $k$ the least exponent prime to $2^n - 1$ whose norms are the
  Conway generators of the subfields, and $P_n$ is the minimal polynomial of $\rho_n$. So
  every $n \le 128$ has a polynomial-basis field with a primitive generator compatible across
  subfields, and GF(2^128) now has an isomorphism with the nimbers. `embed` and
  `conway_generator` treat Conway and pseudo-Conway fields alike.
  Data `src/pseudo_conway_table.jl` from `research/nimber_closure/pseudo_conway.jl` (about 1 min;
  Pohlig–Hellman, with Pollard rho for $2^{61} - 1$) and `mersenne_factors.py` (GNU `factor` plus
  `sympy.isprime`). Verified: `test/pseudo_conway.jl` (1 931 tests: irreducibility, primitivity
  with a prime list shown to exhaust $2^n - 1$, $C_m(x^e) = 0$ evaluated directly, the rule
  recomputed in `nim_field(n)`, isomorphisms, embeddings against `embed_horner`, JET); full
  `Pkg.test()` passes (2 636 022 tests, Aqua, JET). Not verified: CI, Julia 1.10; Lübeck's current data, which may
  have true $C_n$ for some of these degrees (his site is not on the network allowlist).

- **J1a: Conway → Conway `embed` through On_2** (2026-11-21, maintainer: "Confirmed, and yes, wire
  Conway → Conway through On_2!"): $\psi_n^{-1} \circ$ inclusion $\circ\, \psi_m$, three
  byte-table maps; 3.5–34 ns per element against 365 ns – 2.4 µs for the Horner embedding
  (`src/polyfield.md`). The Horner code is kept as `embed_horner`, the test reference
  (agreement for every table pair $m \mid n$). Nimber → Conway of degree $2^k$ is now the
  nimber inclusion plus one map. Verified: full `Pkg.test()` passes (2 634 078 tests, Aqua,
  JET). Not verified: CI, Julia 1.10.
  The root rule for the Conway ↔ rank isomorphisms and decision 0(a) are confirmed (below).

- **J10: `embed` between `nim_field` and the Conway fields** (2026-11-21; `src/nimfield.jl`, note
  `src/nimfield.md`, "Conway fields"; data `src/nim_conway_roots.jl` from
  `research/nimber_closure/conway_roots.jl`). Isomorphisms `conway_field(n)` ≅ `nim_field(n)` for
  all 113 table degrees: $\alpha_n \mapsto \rho_n$, the root of $C_n$ in
  $\mathbb{F}_{2^n} \subset \mathbf{On}_2$ compatible with every $\rho_m$ ($m \mid n$) and of least
  rank. That reproduces the provisional nimber convention (a) for $n = 2^k$ (so the nimber maps
  are unchanged) and extends it; confirmed by the maintainer. Number of
  compatible roots found = $n / \operatorname{lcm}\{m \mid n, m < n\}$ for every $n$, as predicted.
  `embed(nim_field(n), x::Conway_m)` and `embed(Conway_n, x::Nim/Nimber)` for $m \mid n$, by
  byte tables; Nimber → Conway of non-power-of-two degree now goes through `nim_field(n)` too.
  Verified: full `Pkg.test()` passes (2 631 022 tests, Aqua, JET incl. `@test_opt` on the new
  paths): root conditions recomputed for every $n$, homomorphisms, inverse maps, bijective for
  $n \le 12$, all commuting squares for table pairs $m \mid n$. Measured: 0.6 ns (degree 12) to 11 ns
  (degree 127) per isomorphism, against 2.4 µs for the Horner Conway embedding 21 → 126
  (`src/nimfield.md`). Not verified: CI, Julia 1.10.

- **GitHub issues #2–#5 and the failing Julia CI on `main`** (2026-11-21). CI: the `Julia min`
  job failed at `setup-julia` ("Unable to locate project file with project input: ."), because
  `version: min` reads `[compat]` from the repository root; `julia.yml` now passes
  `project: <package>`. #2: `MulBy` has only an inner constructor that builds its table. #3: bulk
  `rand!` takes the pointer path only when the element type is laid out as its storage integer
  (`storage_layout`), and masks in a `finally`. #4: `elements(F)` is an iterator (`Elements{F}`)
  with `SizeUnknown` from GF(2^64) on (`length` throws `OverflowError`). #5: `.*`/`.+` of
  `BitslicedVector`s expand a length-1 operand. Regression tests in `test/bulk.jl` and
  `test/nimber.jl`. Verified: `nimber.jl`, `bulk.jl` and `constmul.jl` pass locally on Julia 1.13.1,
  and the #4 tests fail on the old code; the full `Pkg.test()` (Aqua, JET included) passes,
  2 622 620 tests. Not verified: CI, Julia 1.10.
  #6 (matmul crossovers by shape) is still open: it needs benchmarks, not a fix.
- **R3: tower digits = binary digits, DiMuro's Lemma 1.1** (`lean/FiniteFields/NimberTower.lean`,
  note [[Rank encoding is order-preserving]], new section): for a tower of generators
  $g_j = {*}2^{a_j}$ satisfying `IsTower` (rings, `X ^ u_j ≤ leastNoRoots`, each above the tower
  below), the nim-monomial $g_k^{e_k} \cdots g_1^{e_1} {*}2^i$ is ${*}2^{a_k e_k + \dots + i}$
  (`mono_eq`, via CombinatorialGames' `IsRing.pow_mul_eq`); that exponent is strictly increasing in
  the lexicographic tower-digit order; so a basis reduced echelon for tower digits (as R1 computes)
  gives an order-preserving rank (`elem_lt_of_rank_lt`). `isTower_F4` shows the hypotheses are
  satisfiable. No `sorry`, standard axioms only (`#print axioms`), `lake build` passes.
  Not formalized: that R1's concrete towers satisfy `IsTower` (DiMuro Thm 3.1, Lenstra's
  $\alpha_u$; approved 2026-12-26). Checked by reading the code: R1's digit index (`On2.jl` header,
  `rank_encoding.jl` `digit`/`topdigit`: flat index $\sum e_j \cdot \text{stride}_j$, top generator
  largest stride, then the scalar bit) is the lexicographic order of the Lean statement.
  Local R3 recheck (2026-12-28) passed with `lake env lean FiniteFields/NimberTower.lean`.
  `#print axioms` reported only standard axioms for `mono_eq` and `elem_lt_of_rank_lt`. Lean CI was not rerun.

- **R2 on CombinatorialGames' `Nimber`** (`lean/FiniteFields/NimberDigits.lean`): binary digits of
  ordinals; nim-addition = symmetric difference of digits, ordinal order = colex of digits, and the
  rank encoding is order-preserving for any reduced echelon family of nimbers
  (`nimSum_lt_of_rank_lt`); no `sorry`, standard axioms only, `lake build` passes. New Lean
  dependency CombinatorialGames `061f2c9` (last commit on v4.36.0; builds against our mathlib tag).
  Policy recorded: other Lean libraries before own definitions (`AGENTS.md`, `Lean and mathlib`).
  Not formalized: existence of echelon bases (tower digits: R3, above).
  Not verified: the Lean CI run (`lean.yml`) with the new dependency.

- **J10: `nim_field(n)` for every $n \le 128$** (`src/nimfield.jl`, note `src/nimfield.md`, data
  `src/nim_data.jl` generated from R1, tests `test/nimfield.jl`, benchmark `bench/nimfield.jl`):
  `Nimber` for $n = 2^k$, `Nim{n, T}` otherwise, elements stored as ranks; products 3.6–58 ns
  (Conway + three byte-table maps); `embed`, `==`, `hash`, promotion across all degrees through
  $\mathbf{On}_2$; `minimal_degree`/`reduce_field`. Verified: `Pkg.test()` passes (2 622 552 checks,
  Aqua, JET), including agreement with the R1 data for every degree.
- **R2: the order-preservation proof** ([[Rank encoding is order-preserving]]) and its combinatorial
  step in Lean (`lean/FiniteFields/RankEncoding.lean`, no `sorry`; `lake build` passes).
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
MathStruct. Details in git and [[Backlog - Done|Done]].

## Next

Within the approved J1a (Backlog, "J1a — Representations, remaining"): bulk operations for
`PolyElement`, Conway → Conway embeddings by byte tables, pseudo-Conway fields and table
strategies for small degrees are all done. Remaining at low priority: option (c), all $n$
isomorphisms between any `poly_field` (AES, GHASH) and the compatible system, with `embed`
using the one of least rank. Within J8b only ARM `PMULL` and GPU kernels remain (not doable in
this container). **J3 is complete** (inversion strategies, faster Euclid, direct division, and
bulk inversion via Montgomery's trick are all done).

**The subfield-geometry round (Backlog R7–R12 and J12–J16), approved 2026-12-17** (maintainer:
"The round J12–J16 and R7–R12 is approved, start with J12"), is **complete** (J12–J16 and R7–R12
all done). No new Python. `research/finite_learning/checks.py` stays untouched and every check is a
Julia test in `research/finite_learning/test_r6.jl`. Retained the requested `r6_*` filenames
pending a naming decision.

The remaining approved representation work is low-priority **J1a** option (c)
(AES/GHASH isomorphisms).

**R18 complete** (2026-12-27). All 7,507 exact scores matched enumeration.
Cached coordinate search was fastest on the R16 pilot. Independent tables increased
loss on 22 of 215 coupled sweeps. See `research/finite_learning/r18_protocol.md`
for timings, memory and limitations. **R19** is complete in [[Exact pullback of change costs]].
Lean proves trace representation iff the change map is additive, with no new sorry.
R15–R66 are complete. No candidate qualified for cellular automaton transfer.

**Proposed only.** [[Backlog - Research]] R67 supplies exhaustive GF(16) fixtures for Lenticulum F65. R68 tests local rule learning for F67. The equilibrium experiment in Lenticulum F66 is separate from the earlier transfer test.

Also approved on 2026-12-27 are **J13b** (fast `DynNim` Frobenius powers) and **J12b** (nimber norms by the tower recursion).

Still awaiting approval are **J9b** (smallest field for Conway fields; now possible,
J1a exists); **J8f**; a cache-blocked transpose in `CLMulMatMul`; faster small bitsliced products;
**FF-P1**; **J1b** (arbitrary $n$, above 128); linear algebra (V5). Seen earlier, not measured:
in the scalar GF(2^16) `LazyMulBy` loop the size of the global `NIM256_MUL` table is reloaded
every element.

## Decisions in force (maintainer, 2026-11-19)

- (2026-11-21) **Prefer the choices that give more structure over those that do not or are
  arbitrary** ("I would like to have the choices that afford more structure, over the ones that
  don't or are arbitrary"). Cryptography is a low priority.
- (2026-11-21) Pseudo-Conway polynomials from On_2: [[ADR-0006 Pseudo-Conway polynomials from On2]].

- (2026-11-21, "Confirmed") Conway ↔ rank-encoded isomorphisms: $\alpha_n \mapsto$ the root of $C_n$
  in $\mathbb{F}_{2^n} \subset \mathbf{On}_2$ compatible with all $\alpha_m$, $m \mid n$, of least
  rank; for $n = 2^k$ the smaller-integer root $r_k$ (former open decision 0(a)).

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

00. **Next** within J1a is the low-priority AES/GHASH isomorphism work, option (c).
   (J3 is complete.)
   J9b for Conway fields still needs approval. Julia 1.10 support dropped (floor 1.11) because the tests stall there
   (FF-P5, open); say if 1.10 matters and it should be investigated.
0. **J1a decisions taken provisionally (2026-11-21), please confirm or change:**
   (a) *confirmed 2026-11-21, see "Decisions in force"*; (b) no implicit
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
3. **`main`:** `dev-danielb` now contains all of `main` (merged 2026-12-15) plus the J10/J1a work,
   the CI fix and R3; merging `dev-danielb` into `main` (a fast-forward) is the maintainer's call.
   Earlier: merged on 2026-11-19 at the maintainer's request (fast-forward to `40cd1c2`, J2a).
   That push should run `julia.yml`, `lean.yml` and `pages.yml`; their results could not be
   read from the session (no GitHub API access), so check the Actions tab and the site.
4. **Milestones** (deferred).

## Known issues

- `lake build` warns that `lean/FiniteFields.lean` should start with `module` (mathlib uses the
  module system). Adopt it with the Lean layout (L0).
- Wikilinks use two styles (`[[Decisions/…]]` and `[[Project/Decisions/…]]`); move to by-name links
  with V0.


## Planned follow-up

R14 results are in `research/finite_learning/results/r14_summary.md`.
The larger R10 fields would require a scalable alternative to R13's exhaustive table.
