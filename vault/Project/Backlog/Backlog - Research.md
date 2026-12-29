#overview

> Research in the project backlog. See [[Project/Backlog|Backlog]] for the full index.

## R — Research

On 2026-12-26 the maintainer approved all current research items (“The R items are all approved!”).

**R1 follow-up.** Prove in Lean that the concrete towers of R1 satisfy
`NimberTower.IsTower` (DiMuro Thm 3.1, Lenstra's $\alpha_u$, CombinatorialGames'
`proof_wanted leastNoRoots_omega0`).

The finite learning theory program (proposed 2026-12-15; R4, R5 and R6 approved and done, see
*Done*; notes [[Learning as decoding]], [[Subfield-guided learning]], [[Backprop over finite fields]],
[[Functions over a finite field form a Cartesian difference category]]). Follow-ups, proposed
2026-12-15, **approved 2026-12-26**:

- **R5b — The lattice prior under noise.** R5 was noiseless. Repeat with a fraction of corrupted
  labels (RANSAC or decoding inside each class $H_d$), and with targets *near* a subfield class
  (a few coefficients outside $\mathbb{F}_{2^d}$): does SRM still pick the right class, and at
  what cost?
- **R6b — Lean, after R6.** The closure of the objects $K^k$ under products as a categorical
  statement; alternative reverse axioms for arbitrary functions beyond the exact
  trace representation ruled out by [[Exact pullback of change costs]]; and the decision whether
  to depend on `google-deepmind/formal-papers-2020` (`arxiv/2011.12600`) instead of
  `lean/FiniteFields/DifferenceCategory.lean`.

### Subfield-geometry learners (the "R6 task list", requested by the maintainer 2026-12-17)

A second round after R4/R5, on the two research notes [[Subfield-guided learning]] and
[[Learning as decoding]]: graded additive distances on pre-activations, controlled-degree
activations, and rational (cleared-denominator) decoding over the divisor lattice. **No new
Python**: `checks.py` stays as it is, every primitive is a Julia library feature (J12–J16) and
every check a Julia test. Proposed 2026-12-17, **approved 2026-12-17** (maintainer: "The round
J12–J16 and R7–R12 is approved, start with J12"); the library prerequisites are J12–J16 below
(J12 done, see *Done*).

**Open naming question (maintainer):** the task list calls this round "R6" and asks for
`r6_experiment.jl`, `results/r6_rates.csv`, `results/r6_summary.md` and a "Results of R6" section,
but **R6 is already taken** by the Lean Cartesian-difference-category item (done 2026-12-15). The
rows below are numbered R7–R11; the file names are left as the task list asked. Decide whether the
files and the note section become `r7_*` / "Results of R7" instead.

- **R7 — Graded additive distances vs. inversion scrambling.** Measure, on $n \in \{6, 8, 12\}$ and
  every $d \mid n$, that $\ker \phi_E = \mathbb{F}_{2^d}$ for the Frobenius syndrome
  $\phi_E(x) = x^{2^d} + x$ (J13), that $w_H(\phi_E(x))$ takes integer values across $[0, n - d]$
  with bounded step under single-bit flips, and that for $n = 8$ the nimber high-bit length
  separates $\mathbb{F}_2 \subset \mathbb{F}_4 \subset \mathbb{F}_{16} \subset \mathbb{F}_{256}$.
  Then the single-bit neighbour correlation of $w_H(\phi_E(h))$ before and after
  $\sigma(h) = h^{-1}$: the claim to test is that the additive slope survives $Ax + b$ and is
  destroyed by inversion. Needs J13. Checks in `research/finite_learning/test_r6.jl`.
  **Done 2026-12-17** ([[Subfield-guided learning]], "Results of R7"; `GradedDistance.jl`,
  `test_r6.jl`, `r7_experiment.jl`, `results/r7_summary.md`). The kernel is confirmed. The range is
  exactly $[0, n-d]$ in the rank encoding except $d = 3$ ($n - d + 1$). The claim is **refuted as
  stated**: a generic $\mathbb{F}_2$-affine layer already destroys the slope (exact formula,
  $\mathbb{E}\rho = -1/(2^n - 1)$). It survives only layers whose columns have low-weight
  syndromes.
- **R8 — Controlled-degree activations and norm readout, measured.** On $n = 6$ ($d = 2$ through
  $\ker \mathrm{Tr}_{F/E}$, $d = 3$ through an explicit complement since $n/d$ is even) and
  $n = 8$ (nimber upper bits): that `σ_trans` (J14) fixes $E$ pointwise and contracts
  $w_H(x_\perp)$ near $E$. For the readout $f(x) = N_{F/E}(Ax + b)$ with
  $E = \mathbb{F}_{2^4} \hookrightarrow F = \mathbb{F}_{2^8}$ ($k = 2$) and $F = \mathbb{F}_{2^{12}}$
  ($k = 3$): the Boolean algebraic degree over $\mathbb{F}_2$ (J15) is $\le k$ always and $= k$ for
  generic full-rank $\mathbb{F}_2$-affine $Ax + b$. Needs J12, J14, J15.
  **Done 2026-12-17** ([[Subfield-guided learning]], "Results of R8"; `ControlledDegree.jl`,
  `test_r6.jl`, `r8_experiment.jl`, `results/r8_summary.md`). Both claims hold: the gate fixes $E$
  and lowers the transverse weight by exactly the number of runs of $c$ ($\mathbb{E}[w' \mid w] =
  w(w-1)/m$, independent of field and complement); $\deg \sigma_{\text{trans}}^t = t + 1$; $\deg
  N_{F/E} = n/d$ for every $d \mid n$, and $= k$ for **every** full-rank layer (affine invariance),
  $\le \min(k, r)$ at rank $r$.
- **R9 — Rational decoding over the divisor lattice.** `rational_solve(xs, ys, d, r1, r2)` and
  `rational_srm_solve(xs, ys, r1, r2)` in `research/finite_learning/` (new
  `RationalDecoding.jl`, or inside `SubfieldLattice.jl`): the homogeneous cleared-denominator
  system $y_i Q(x_i) - P(x_i) = 0$ over $\mathbb{F}_{2^d}$, expanded over $\mathbb{F}_2$ exactly as
  `subfield_solve` does and solved with the existing `bit_solve`. Counting bound: $(P, Q)$ with
  $\deg P \le r_1$, $\deg Q \le r_2$ has $r_1 + r_2 + 2$ coefficients, so $r_1 + r_2 + 1$ degrees of
  freedom modulo scaling, and the threshold should be about
  $\lceil d(r_1 + r_2 + 1)/n \rceil$ **non-pole** samples. Canonicalise $(P, Q)$ by dividing out
  $\gcd(P, Q)$ (J16) and normalising the leading nonzero coefficient of $Q$ to 1. Poles: since
  $\sigma(0) = 0$, at the at most $r_2$ inputs with $Q(x_i) = 0$ the equation reads
  $-P(x_i) \neq 0$; filter them (minimal-subset/RANSAC or residual rejection, reusing
  `field_ransac`) and verify exactness on held-out points. Needs J16.
  **Done 2026-12-17** ([[Learning as decoding]], "Rational decoding (R9)"; `RationalDecoding.jl`,
  `test_r6.jl`). Signatures as above plus a `poles` keyword (`:none`, `:clear` = solve for
  $(PQ, Q^2)$, which holds at poles, `:ransac` = own sample-level RANSAC, not `field_ransac`) and a
  `certified` flag: orbit mass of the regular samples under $x \mapsto x^{2^d}$ above $r_1 + r_2$
  (strict) or $r_1 + 2r_2$ (with poles) proves uniqueness in the class (proof in the note). For full
  orbits the strict condition is exactly $\lceil d(r_1 + r_2 + 1)/n \rceil$ samples. SRM returns
  the certified class of least $d$.
- **R10 — The experiment** (`r6_experiment.jl`, `results/r6_rates.csv`, `results/r6_summary.md`,
  R5's format: $m_{50}$, $m_{90}$, runtimes). Fields `nim_field(12)` and `GF2_16`, every $d \mid n$,
  $m \in \{2, 4, 8, 16, 32, 64, 128, 256\}$. *Setup A*, one-layer rational targets over
  $\mathbb{F}_{2^d}$ (Möbius $c_2(c_1x + b_1)^{-1} + b_2$ and general degree-$(2,2)$
  $P(x)/Q(x)$): compare polynomial `srm_unique`, fixed-field `rational_solve`, lattice
  `rational_srm_solve` and the $(1+\lambda)$ ES of R11. *Setup B*, depth-2 mixed SPN targets
  $f(x) = \sigma(A_2\sigma(A_1x + b_1) + b_2)$ with $\mathbb{F}_{2^d}$-structured and with general
  $\mathbb{F}_2$-affine layers: locate where rational SRM and local search both hit the depth-2
  wall. Needs R8, R9, R11.
  **Done 2026-12-17.** Full grid, ten trials per cell, Julia 1.13.1. See
  `research/finite_learning/results/r6_summary.md` for thresholds and timings.
  Structured depth two has a recoverable inner-zero exception (R10 regression tests).
- **R11 — A $(1 + \lambda)$ evolution-strategy baseline.** Local search over affine
  pre-activations, `minimal_degree` fitness against syndrome-regularised fitness
  $L_{\text{data}}(f) + \alpha \sum_i w_H(\phi_E(Ax_i + b))$ ($\alpha$ the regularisation weight,
  kept notationally distinct from the offspring count $\lambda$). The control for R10: does the
  graded distance of R7 actually help a search that has no algebraic solver? Needs J13.
  **Done 2026-12-17** ([[Subfield-guided learning]], "Results of R11"; `EvolutionSearch.jl`,
  `test_r6.jl`, `r11_experiment.jl`, `results/r11_summary.md`, `results/r11_rates.csv`). The ES is
  $(1 + \lambda)$, $\lambda = 16$, per-bit rate $1/(n(n+1))$, neutral acceptance, with uniform
  random search on the same budget as control; both activations (inversion and the R8 gate) and
  both target kinds (generic and structured layers). Answers: the `minimal_degree` fitness fails in
  272 of 272 runs (its global minimum is a constant network, tested); the syndrome regulariser does
  **not** help ($\alpha = 0.1$: 11 and 31 successes against 9 and 34 unregularised, also with
  structured targets) and $\alpha = 1$ destroys the search (1 of 136); what decides success is the
  activation's algebraic degree, not the fitness (gate 32–34 of 136, inversion 9–20); nothing is
  solved at $n \ge 8$ within $2 \cdot 10^5$ evaluations.
- **R12 — The two notes after this round.** In [[Subfield-guided learning]]: replace the
  Galois-orbit conjecture with the sharper obstruction (Frobenius acts transitively only within one
  minimal polynomial, leaving $\sim 2^n/n$ orbits, while the actual theorem is that
  $\mathbb{F}_{2^n}$ carries no nontrivial metric compatible with its field operations, since
  $x^{2^n - 1} = 1$ forces $|x| = 1$), and document the $\sigma$ alternatives with their measured
  outcomes (piecewise subfield-identity and its $2^{-n/2}$ sparsity, transverse gates with the odd
  vs. even $n/d$ split, linear extensions in $\mathbb{F}_{2^{kn}}$ with the $N_{F/E}$ readout).
  In [[Learning as decoding]]: answer Open Question 3 with the boundary this round establishes
  (polynomials → Reed–Muller/Reed–Solomon; unmixed one-layer rational maps → linear algebra after
  clearing denominators, capturing reduced degree $2^n - 2$ near
  $\lceil d(r_1 + r_2 + 1)/n \rceil$ non-pole samples; depth $\ge 2$ mixed → multiplicative
  denominator blowup and key-recovery hardness), and add a "Results" section with the measured
  thresholds, pole-handling notes and runtimes. Needs R7–R11.
  **Done 2026-12-23** ([[Subfield-guided learning]], "The sharper obstruction" and "Alternatives to
  inversion and their measured outcomes (R12)"; [[Learning as decoding]], "Results of R10" and
  updated Open Question 3). Completes the subfield-geometry round R7–R12.

R14 is complete. See [[Backlog - Done]]. Follow-ups outside the measured scope

- General unnormalized coefficients.
- Label noise.
- Latent coordinates.
- Scaling to larger fields.
- Intractable normalization.

### Learning from finite changes (proposed 2026-12-22)

Can a backward pass find useful parameter changes more cheaply than trying them one at
a time, and do the resulting models generalize? Approved 2026-12-26. Start with
**R15 → R16 → R17 → R18** for a pilot. The Lean work in R19 can proceed independently
after R15. R13 and R14 address different questions and are not prerequisites.

- **R15 — Done 2026-12-27.** `research/finite_learning/r15_protocol.md` specifies
  the exact batch score, move selection and table costs. Its hand checks cover composition,
  pairing, copying and a shared bias. R16–R18 carry the implementation checks.

- **R16 — Done 2026-12-27.** `research/finite_learning/r16_experiment.jl` generates paired
  trials and independent-label controls for four circuits over GF(2), GF(4) and GF(16).
  `test_r16.jl` checks all assignments over the two smaller fields. See `r16_protocol.md`
  for the audit, benchmark, split sizes, seeds and comparison budgets.

- **R17 — Done 2026-12-27.** `research/finite_learning/r17_experiment.jl`
  compares uniform search, exhaustive coordinate descent, formal proposals, R4 Boolean
  reverse derivative ascent and the real MLP. See `r17_protocol.md` for budgets, sources
  and results, and `test_r17.jl` for polynomial and checkpoint checks.

- **R18 — Done 2026-12-27.** See `research/finite_learning/r18_protocol.md`
  for exact tree and joint tables, the R15 copying regression and matched R17 timings.
  Cached coordinate search had the lowest median time in all nine cells. Independent
  tables increased training loss in 22 of 215 coupled sweeps.

- **R19 — Done 2026-12-27.** [[Exact pullback of change costs]] and
  `lean/FiniteFields/ReverseCost.lean` prove the R15 identities, trace representation
  criterion, multiplication counterexample and real transpose rule. R6b retains
  product closure, dependency choice and alternative reverse axioms.

- **R20 — Probabilistic learning and Lenticulum. Done 2026-12-27.**
  `research/finite_learning/r20_protocol.md` records the enumerated posterior,
  single-example tree checks, loopy sum-product diagnostics, R17/R18 comparisons
  and pinned optional Mycelium adapter. See `results/r20.csv` in the same directory.
  The pilot covers the R16 tree on GF(2) and GF(4).

- **R21 — Progressive subfield training. Done 2026-12-27.**
  R5 teacher strata and R16 trees in GF(16), seven matched search plans.
  Progressive training beat nested random subsets but lost 3.65 percentage
  points against direct search. All frozen models occupied three bytes.
  Adaptive promotion and compression did not qualify. See
  `research/finite_learning/r21_protocol.md` and `results/r21.csv`.

- **R22 — Decide what scales. Done 2026-12-27.** See
  [[What scales in finite-field learning]] and
  `research/finite_learning/r22_protocol.md` and `results/r22*` alongside it.
  The paired grid varied depth, width, sample count and sharing. No candidate
  met the accuracy and speed trade-off against all matched baselines.
  Cellular automaton transfer was conditional and did not trigger.

- **R23 — Algebraic recovery of product trees. Done 2026-12-27.**
  [[Recovering four-input product trees by rank]] gives the rank argument and
  replay. Linear solving matched enumeration on every fresh prefix and
  was faster at all five sizes. See `research/finite_learning/r23_protocol.md`.
- **R24 — Wider product trees. Approved and done 2026-12-27.**
  Count consistent seven-offset trees over GF(16) and compare with linear lifting.
  At eight rows 94/100 teachers were uniquely identified. Six still had a second
  explanation. See [[Counting eight-input product trees]] and
  `research/finite_learning/r24_protocol.md`.
- **R25 — Hidden balanced tree topology. Approved and done 2026-12-27.**
  Search all 315 layouts and certify function and structure separately.
  At 16 rows one of 100 teachers had three indistinguishable layouts.
  See [[Recovering hidden product tree layouts]] and
  `research/finite_learning/r25_protocol.md`.
- **R26 — Algebraic sibling discovery. Approved and done 2026-12-27.**
  With chosen inputs, recover balanced trees by first and mixed differences.
  All 300 functions matched and 294 layouts matched across three widths.
  See [[Finding product tree siblings with chosen inputs]] and
  `research/finite_learning/r26_protocol.md`.
- **R27 — Recovery without a global nonvanishing point. Approved and done 2026-12-27.**
  Match first differences across 24 points. All 300 functions and 275 layouts
  matched at 32, 64 and 128 inputs. See [[Matching product tree derivatives]]
  and `research/finite_learning/r27_protocol.md`.
- **R28 — Adaptive sampling and candidate verification. Approved and done 2026-12-27.**
  All 300 functions matched at 128, 256 and 512 inputs. See
  [[Adaptive sampling for product trees]] and `research/finite_learning/r28_protocol.md`.
- **R29 — Unbalanced product trees. Approved and done 2026-12-27.**
  Random trees and combs through 128 inputs, with a nonzero offset control.
  See [[Recovering unbalanced product trees]] and `research/finite_learning/r29_protocol.md`.
- **R30 — Deterministic reconstruction and verification. Approved and done 2026-12-27.**
  [[Certifying read-once product trees]] proves uniqueness after flattening,
  a deterministic search bound and a quadratic oracle check for a proposed tree.
- **R31 — Live-point query complexity. Approved and done 2026-12-27.**
  [[Query lower bounds for product trees]] rules out polynomial worst-case
  query budgets for live-point search and exact recovery with constant success.
- **R32 — Trees with nonzero offsets. Approved and done 2026-12-27.**
  [[Learning product trees with nonzero offsets]] proves an expected cubic
  query bound using [[Random inputs in nonzero-offset trees]].
- **R33 — Implement and measure R32. Approved and done 2026-12-27.**
  [[Benchmarking exact product tree recovery]] checks small teachers
  exhaustively and compares against R29 through 512 inputs.
- **R34 — Certified discovery with exact fallback. Approved 2026-12-27, done 2026-12-28.**
  [[Certifying product tree proposals]] combines R29, R30 and R33 and
  compares paired query counts through 512 inputs.
- **R35 — Sparse deterministic verification. Approved and done 2026-12-28.**
  [[Linear certificates for product trees]] proves that $2n-3$ pairs
  suffice under R34's promise, for $3n-2$ calls including base and singles.
- **R36 — Implement and measure R35. Approved and done 2026-12-28.**
  [[Benchmarking linear product tree certificates]] compares R34 and R36
  through 512 inputs and measures the discovery share of oracle calls.
- **R37 — Targeted discovery. Approved and done 2026-12-28.**
  [[Targeted sampling for product trees]] compares cached representative
  probes with R36 through 512 inputs, retaining its verifier and fallback.
- **R38 — Reuse discovery observations. Approved and done 2026-12-28.**
  [[Reusing discovery observations for product trees]] compares verification
  at cached live points with R37 and bounds their availability.
- **R39 — Two dense discovery samples. Approved and done 2026-12-28.**
  [[Two initial samples for product trees]] separates deferring probes
  from lowering initial evidence and measures the cost of retries.
- **R40 — Selective backtracking. Approved and done 2026-12-28.**
  [[Selective retries for product trees]] measures bounded local repairs against R37
  and R39 with unchanged verification and fallback.
- **R41 — First merge diagnostics. Approved and done 2026-12-28.**
  [[First merge errors in product trees]] labels the earliest divergence
  from each teacher on paired R39 and R37 initial proposals.
- **R42 — Stronger evidence for leaf pairs. Approved and done 2026-12-28.**
  [[Evidence for leaf pairs in product trees]] compares floors four and five
  with R37 on retries and total oracle calls.
- **R43 — Cached derivative sparsity. Approved and done 2026-12-28.**
  [[Derivative sparsity in product trees]] tests a strict majority rule
  on archived and fresh seeds. No wins on either set.
- **R44 — Mostly nonzero derivatives. Approved and done 2026-12-28.**
  [[Mostly nonzero derivatives in product trees]] saved 2603 calls on
  fresh combs and tied on every fresh random tree.
- **R45 — Paired attachments. Approved and done 2026-12-28.**
  [[Paired attachments in product trees]] found 459 calls saved on
  200 intermediate trees. Exact fallback dominated total calls.
- **R46 — Growing the sample budget. Approved and done 2026-12-28.**
  [[Growing the sample budget for product trees]] cut intermediate calls
  by 24.2% with 32 wins, 116 ties and 52 losses.
- **R47 — Evidence at failed merges. Approved 2026-12-28, done 2026-12-29.**
  [[Evidence at failed product tree merges]] found 41 wrong pairs with
  zero informative rows at 96 columns and 29 still without evidence at 192.
- **R48 — Deferred leaf pairs. Approved and done 2026-12-29.**
  [[Deferring silent leaf pairs]] left the same 82 fallbacks on 300
  teachers. The first error moved later in 35 and earlier in one.
- **R49 — Short-circuit comparisons. Approved and done 2026-12-29.**
  [[Short-circuiting product tree comparisons]] saved 19.1% of fallback
  calls with exact recovery on all 82 archived cases.
- **R50 — One-row retargeting. Approved and done 2026-12-29.**
  [[One-row retargeting for product trees]] saved 6.2% of R49 fallback
  calls and recovered all 82 teachers. One row sufficed 941 times in 3,500.
- **R51 — Two-leaf retargeting. Approved and done 2026-12-29.**
  [[Two-leaf retargeting for product trees]] saved 2,504,835 calls over
  R50. The first eligible second pivot worked in 129 of 2,541 attempts.
- **R52 — Several second pivots. Approved and done 2026-12-29.**
  [[Several second pivots for product trees]] saved 4,499,537 calls over
  R51 at cap 16, with 67 wins, eight ties and seven losses.
- **R53 — Distinct partner labels. Approved and done 2026-12-29.**
  [[Distinct partner labels for product trees]] saved 215,704 calls
  over the first four partners and recovered all 82 teachers exactly.
- **R54 — Partial partner rows. Approved and done 2026-12-29.**
  [[Partial partner rows for product trees]] stopped early on 35,393
  of 36,156 attempts. Calls fell 0.14% with 74 wins and eight ties.
- **R55 — Wider partner search. Approved and done 2026-12-29.**
  [[Wider partner search for product trees]] reduced full rebuilds from
  2,076 to 17. Both wider policies recovered all 82 teachers exactly.
- **R56 — Timing wider partner searches. Approved and done 2026-12-29.**
  [[Timing wider partner searches for product trees]] measured 216 exact
  recoveries. At 512 leaves median paired time fell 61.52% against cap
  sixteen while allocated bytes rose 14.16%.
- **R57 — Reusing candidate buffers. Approved and done 2026-12-29.**
  [[Reusing candidate buffers for product trees]] matched R56 calls and
  rebuilds on all 24 teachers. Median allocated bytes fell 0.0120% at
  256 leaves and 0.0072% at 512.
- **R58 — Filter capture. Approved and done 2026-12-29.**
  [[Capturing the mixed derivative by value]] reduced median paired
  allocated bytes by 60.93% at 256 leaves and 50.07% at 512.
  All 24 teachers ran faster with identical search counts.
- **R59 — Teacher workspace. Approved and done 2026-12-29.**
  [[Reusing product tree evaluation storage]] eliminated measured batch
  allocations. Recovery was faster on 12 fully paired teachers and
  slower on 12 half-paired teachers. All 144 runs were exact.
- **R60 — Counterbalanced timing. Approved and done 2026-12-29.**
  [[Counterbalancing product tree evaluation order]] reproduced the R59
  recovery split in both shape positions. All 192 recoveries were exact.
- **R61 — Gate order. Approved and done 2026-12-29.**
  [[Ordering product tree gates by height]] preserved the shape split
  but slowed both evaluators. All 384 recoveries were exact.
- **R62 — Bounded lookahead. Approved and done 2026-12-29.**
  [[Bounded lookahead for product trees]] recovered all 24 trees in each of 32 runs.
  Computing pairs four attachments early improved both evaluators on
  all 24 teachers. [[How to recover a product tree]] summarizes the
  evidence for choosing a learner.
- **R63 — Combined learner. Approved and done 2026-12-29.**
  [[Combining targeted discovery and exact recovery]] paired R37 discovery
  and certification with R58 recovery. All 54 pairs were exact with 33
  wins and 21 ties on total calls.
- **R64 — End-to-end timing. Approved and done 2026-12-29.**
  [[Timing the combined product tree learner]] repeated the R63 grid four
  times. R63 ran faster and allocated fewer bytes on all 33 fallback teachers.
- **R65 — Larger trees and branching. Approved and done 2026-12-29.**
  [[Branching and product tree recovery]] compared 36 trees at 512 and 768
  leaves. R63 saved 73.76% of pooled calls. Balanced trees tied on calls.
- **R66 — Discovery across tree shapes. Approved and done 2026-12-29.**
  [[Discovery along a product tree spine]] tested seven shapes at two widths.
  All 24 R65 endpoints reproduced. Fresh trees at 768 leaves passed in
  5 of 12 cases at 24 blocks and 12 of 12 at 12 blocks.

## Proposed after R66 · awaiting implementation approval

- **R67 — Reference cases for finite-field factor graphs.** Support
  [Lenticulum F65–F69](https://github.com/MathStruct/Lenticulum.jl/blob/dev-danielb/vault/Project/Feature%20Backlog/Backlog%20F%20Families.md)
  from `research/finite_learning/` using `FiniteFieldArithmetic.jl`. Fix the
  GF(16) representation, label order and seeds. Enumerate addition, multiplication
  and affine relations in every direction, including zero multipliers.
  For tiny trees with rational evidence weights and integer costs, enumerate
  assignments to obtain exact marginals and minimum costs with all ties.
  Include contradictory clamps and flag impossible evidence before normalizing.
  Export versioned fixtures with a reproducible generator. Check by round trip
  and direct substitution. Lenticulum owns message passing and timing.
- **R68 — Identify local rules for Lenticulum F67.** After R67, generate
  held-out local relations and compare exact learners with lookup tables
  under equal observation budgets. Separate chosen noiseless queries from
  passive, incomplete and noisy observations. Report exact rule recovery,
  abstentions and unseen-input error. Export learned rules with their
  assumptions and reserve certificates for cases satisfying the teacher promise.
