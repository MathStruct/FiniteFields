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
