#overview

> Research in the project backlog. See [[Project/Backlog|Backlog]] for the full index.

## R — Research

Nothing open. Proposed, not approved: Lean proofs that the concrete towers of R1 satisfy
`NimberTower.IsTower` (DiMuro Thm 3.1, Lenstra's $\alpha_u$, CombinatorialGames'
`proof_wanted leastNoRoots_omega0`).

The finite learning theory program (proposed 2026-12-15; R4, R5 and R6 approved and done, see
*Done*; notes [[Learning as decoding]], [[Subfield-guided learning]], [[Backprop over finite fields]],
[[Functions over a finite field form a Cartesian difference category]]). Follow-ups, proposed
2026-12-15, **not approved**:

- **R5b — The lattice prior under noise.** R5 was noiseless. Repeat with a fraction of corrupted
  labels (RANSAC or decoding inside each class $H_d$), and with targets *near* a subfield class
  (a few coefficients outside $\mathbb{F}_{2^d}$): does SRM still pick the right class, and at
  what cost?
- **R6b — Lean, after R6.** The closure of the objects $K^k$ under products as a categorical
  statement; whether the trace-pairing dagger makes functions over $K$ a *reverse* difference
  category (needs a definition: none found in Alvarez-Picallo–Lemay); and the decision whether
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

- **R13 — Active learning over the subfield lattice** (added 2026-12-17, implementation
  pending approval). Can a learner choose inputs that reduce the number of labels needed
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

- **R14 — Implicit relation learning and branch sampling** (added 2026-12-17, protocol drafted,
  implementation pending approval). Can a learner recover a relation rather than a directed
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

### Learning from finite changes (proposed 2026-12-22)

Can a backward pass find useful parameter changes more cheaply than trying them one at
a time, and do the resulting models generalize? Implementation awaits approval. Start with
**R15 → R16 → R17 → R18** for a pilot. The Lean work in R19 can proceed independently
after R15. R13 and R14 address different questions and are not prerequisites.

- **R15 — Specify the learning problem and the exact reference calculation.** Start from
  R6 and [[Functions over a finite field form a Cartesian difference category]]. Write a
  protocol under `research/finite_learning/` with types, examples and a list of claims to test.
  Separate a model $f:P\times X\to Y$, admissible parameter changes, and evaluation in an
  ordered additive monoid $V$. Start with natural-number error counts. Specify how to
  aggregate examples, break ties and handle incomparable costs before extending $V$.
  - For a map $g:A\to B$ and a cost $c:B\to V$ on output changes, define
    $B_g(a,c)(h)=c(g(a+h)-g(a))$. Seed example $(x,y)$ with
    $c(d)=L(f(p,x)+d,y)$. Restrict the input change to $(u,0)$ and sum over the batch.
    Require equality with the loss recomputed at $p+u$, including $u=0$.
  - Work through composition, pairing, copying and shared parameters by hand. For a copied
    input, evaluate the joint cost at $(h,h)$. Include the case $z+z$ in characteristic
    two, where changing both copies together must leave the output unchanged.
    Distinguish a function that recomputes the model on demand from a cached table.
    Account for both evaluation time and the $q^k$ entries of a full table on $k$ wires.

- **R16 — Reproducible teacher–student harness (needs R15).** Audit the Julia environment,
  field constructors, R4 drivers and R11 scoring in `research/finite_learning/`. Record the
  project, versions, seeds and commands. Write tests and a benchmark before the driver.
  - Start with $q=2,4,16$, four inputs and a scalar output. Use a binary tree with gates
    $g_w(a,b)=ab+w$ and one independent trainable bias per gate. Add a variant with a
    shared bias and a circuit with branches that rejoin. Include a linear sanity check.
    Enumerate small input spaces, reject constant teachers by a declared rule and log
    rejections. Hide teacher parameters. Score functions, since parameters can be nonunique.
  - Split distinct inputs before training. Reserve validation for tuning and test for final
    scoring. Pair targets, splits and initializations where applicable. Fix sample sizes,
    evaluation and time budgets, stopping rules and seed count before the comparison.
    Check direct enumeration of all parameter assignments on tiny cases. Include an
    unlearnable control with independently random labels.

- **R17 — Baselines and formal differentiation (needs R16).** Implement uniform random
  search and exhaustive single-coordinate descent with equal budgets. Reuse R4's real MLP
  and Boolean reverse derivative ascent where compatible. Document input encoding, output
  decoding, tuning budget and any changes. Include R11 only if its search space matches.
  - For a separate formal-gradient baseline, retain the polynomial circuit syntax. Test
    $x^q$ and $x$ for equal values and different formal derivatives. Specify the rule that
    converts field derivatives to proposed updates and scores them with the same loss.
    Verify gate rules against symbolic expansion. Report Boolean and extension-field
    variants separately. Consult [Wilson and Zanasi](https://arxiv.org/abs/2101.10488)
    and [Golbert](https://arxiv.org/abs/2505.03791) before choosing the Boolean baseline.

- **R18 — Exact and compressed backward costs (needs R16, compare against R17).**
  On a tree, cache forward values and propagate a table of $q$ costs per wire by varying
  one child at a time with its sibling fixed. Aggregate each bias's alternatives across
  examples. Compare every entry with direct reevaluation, then apply one best improving
  move and refresh caches. Match the coordinate baseline's schedule and tie rule.
  - For shared changes, keep joint tables on small groups of wires. Compare independent
    tables, pairwise tables and exact enumeration. Measure memory, cost error, agreement
    on the best move and actual loss after the move. Include the R15 copying regression.
    Try sparse or low-rank representations only after measuring the table bottleneck.
  - Pilot decision: require identical scores and updates in the exact tree case. Report
    time to the same loss against cached coordinate descent, including cache maintenance.
    For approximations, report how often the selected move increases loss. Record a
    negative result if recomputation wins or dependencies erase the savings.

- **R19 — Lean and the scope of the reverse construction (needs R15 and R6).**
  Coordinate with R6b. Search mathlib and other Lean libraries, review
  [Cartesian Difference Categories](https://arxiv.org/abs/2011.12600), Proposition 5.3,
  and [Reverse Derivative Categories](https://arxiv.org/abs/1910.07065). Separate published
  axioms from proposed ones. Reuse `lean/FiniteFields/DifferenceCategory.lean`.
  - Prove identity, $B_{g\circ f}(x,c)=B_f(x,B_g(f(x),c))$, the diagonal rule and the
    R15 batch identity. State minimal hypotheses. Test failure of additivity in the
    change argument with $f(a,b)=ab$ at zero on the two basis vectors.
  - For additive maps and field-valued linear observables, prove compatibility with
    `TracePairing.adjoint`. Keep ordered losses separate. Determine which extra axioms
    would recover a reverse difference category and prove them or exhibit counterexamples.
    As a separate comparison over the reals, derive the transpose-Jacobian rule by
    differentiating a smooth pulled-back scalar cost at zero. Track any `sorry` in the ledger.

- **R20 — Probabilistic learning and Lenticulum (needs R16 and R17).** Specify a prior
  on each weight and a normalized observation model with an explicit label-noise rate.
  Build addition, multiplication and observation factors. Share each parameter across
  examples. Compare exact posterior marginals and predictions by enumeration on tiny
  models with sum-product on trees. Test normalization and impossible observations.
  - On graphs with cycles, log schedule, damping, residuals, iteration caps and failures.
    Compare predictive accuracy, calibration, runtime and memory against R17 and, when
    available, R18. Score a frozen point estimate separately from posterior prediction.
    Before integration, pin a compatible Lenticulum version, check its belief and factor
    interfaces and test an optional adapter against the standalone reference.

- **R21 — Progressive subfield training (needs R16, R17 and tested field embeddings).**
  Reuse R5's subfield controls. Fix the data and evaluation field at $\mathbb F_{16}$.
  Restrict weights successively to $\mathbb F_2\subset\mathbb F_4\subset\mathbb F_{16}$.
  Test that embedding weights preserves predictions before any new update. Check that
  gates and constants commute with embeddings if the computation field also changes.
  - Compare against training directly in the largest field, fixed smaller subfields and
    random subsets of equal size. Match total budgets and fix promotion rules in advance.
    Vary the teacher's coefficient subfield. Report generalization, cost and actual storage.
    Test adaptive promotion and compression only if the fixed schedule shows a benefit.

- **R22 — Decide what scales (needs R18 for the pilot, R20 and R21 for the full comparison).**
  Publish scripts, raw per-seed rows, paired uncertainty intervals and a summary. Vary depth,
  width, sample count and parameter sharing. Report train/test error, exact function recovery
  where enumerable, convergence rate, evaluations, wall time, peak memory and frozen inference
  throughput. Separate compilation and tuning from timed runs. Include failed runs.
  - Predeclare a useful speed or accuracy gain and acceptable trade-offs. Advance methods
    that beat the strongest matched baseline on held-out trials. Otherwise identify the
    limiting resource or counterexample. For a successful method, test transfer to a local
    cellular automaton rule with held-out trajectories and compare against a lookup table.
