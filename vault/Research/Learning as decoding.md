#open-problem #comparison #characteristic-2

> **Research note (2026-12-15), asked by the maintainer**: is there a realistic *finite learning
> theory*? Working answer: yes, and much of it exists under other names. Over $\mathbb{F}_q$,
> supervised learning of polynomial maps is linear algebra when the data are clean and
> **decoding** when they are noisy, and a wrong low-degree hypothesis is wrong almost everywhere,
> so learning means exact identification, not approximation. What this repository could add: the
> canonical subfield lattice of $\mathbf{On}_2$ as an **ordering of hypothesis classes** (an
> Occam prior), replacing the search signal that [[Subfield-guided learning]] looked for and did
> not find.

> Literature, read (numbers checked): S. Shalev-Shwartz, O. Shamir, S. Shammah, *Failures of
> Gradient-Based Deep Learning*, ICML 2017 ([arXiv:1703.07950](https://arxiv.org/abs/1703.07950)),
> Theorem 1 and Section 2: for a random parity on $\{0,1\}^d$ the variance of the gradient over
> the choice of target is at most $G(w)^2 / 2^d$.
> Literature, **not read in this session** (pointers only, no theorem numbers yet): J. T. Schwartz,
> J. ACM 27 (1980) and R. Zippel, EUROSAM 1979 (the Schwartz–Zippel lemma); E. Berlekamp,
> L. Welch, US patent 4 633 470 (1986), and V. Guruswami, M. Sudan, IEEE Trans. Inf. Theory 45
> (1999) (Reed–Solomon decoding); M. Kearns, J. ACM 45 (1998) (statistical queries; parities
> are not SQ-learnable); A. Blum, A. Kalai, H. Wasserman, J. ACM 50 (2003) (learning parity
> with noise in time $2^{O(k/\log k)}$).
> Internal: [[Backprop over finite fields]], [[Subfield-guided learning]],
> [[Canonical extension of the nimbers]].
> Checks: `research/finite_learning/checks.py` (items 6, 7); R4: `FiniteLearning.jl`, `test_r4.jl`,
> `r4_experiment.jl`; R5: `SubfieldLattice.jl`, `test_r5.jl`, `r5_experiment.jl`; R9/R10:
> `RationalDecoding.jl`, `R10.jl`, `test_r6.jl`, `r6_experiment.jl`, `results/r6_summary.md`,
> `results/r6_rates.csv`.

## Setting

A target $f : \mathbb{F}_q^k \to \mathbb{F}_q$ (vector outputs work coordinatewise) and samples
$(x_i, f(x_i))$, $i = 1, \dots, m$. Every function $\mathbb{F}_q^k \to \mathbb{F}_q$ is a unique
*reduced* polynomial (each exponent $< q$; Lagrange interpolation), so the function space has
dimension $q^k$ over $\mathbb{F}_q$. A hypothesis class is a subspace, typically

$$
P(k, r) = \operatorname{span}\{x^\alpha : \alpha_i < q,\ |\alpha| \le r\}, \qquad
N = \dim P(k, r),
$$

the reduced polynomials of total degree $\le r$. With $r < q$ its evaluation code is a
Reed–Muller code; for $k = 1$ a Reed–Solomon code.

## Clean data: learning is Gaussian elimination

A hypothesis $h = \sum_\alpha c_\alpha x^\alpha$ is consistent with the data iff $V c = y$ for
the $m \times N$ evaluation matrix $V$. Gaussian elimination finds a consistent $h$ in
$O(m N^2)$ field operations, or proves there is none (then the target is outside the class).

**Exact identification.** If $h \ne f$ are both in $P(k, r)$ with $r < q$, then $h - f$ is a
nonzero polynomial of total degree $\le r$ and vanishes on at most a fraction $r/q$ of
$\mathbb{F}_q^k$ (Schwartz–Zippel). With $m$ uniform samples, a fixed wrong $h$ survives with
probability at most $(r/q)^m$; a union bound over the $q^N$ hypotheses gives: if

$$
m \ge \frac{N \ln q + \ln(1/\delta)}{\ln(q/r)},
$$

then with probability $\ge 1 - \delta$ the only consistent hypothesis is $f$ itself. For
$r \ll q$ this is barely more than $N$ samples. For a general distribution on inputs the usual
bound for finite classes, $m \ge (N \ln q + \ln(1/\delta))/\varepsilon$ for error $\le \varepsilon$,
follows from the same union bound.

**Contrast with $\mathbb{R}$.** Over $\mathbb{R}$ a learner approximates and the error decreases
with $m$; here a low-degree hypothesis is either exactly right or wrong on a fraction
$\ge 1 - r/q$ of the inputs. There is nothing in between to descend through, which is the
needle-in-plateau obstruction of [[Subfield-guided learning]] seen from the data side.

## Noisy data: learning is decoding

If a fraction of the labels is wrong, the best hypothesis is the codeword of the evaluation code
nearest to the label vector. For $k = 1$: two distinct polynomials of degree $< r$ agree on at
most $r - 1$ points (checks, item 7), so $m$ distinct sample points give a code of minimum
distance $m - r + 1$ and up to $\lfloor (m - r)/2 \rfloor$ wrong labels are corrected uniquely
(Berlekamp–Welch in polynomial time; Guruswami–Sudan list-decode further).

**The field size decides hardness.** The same structure over $\mathbb{F}_2$ with $r = 1$ is
*learning parity with noise*: affine functions $\mathbb{F}_2^k \to \mathbb{F}_2$ have relative
distance only $1/2$, and the best known algorithm takes time $2^{O(k/\log k)}$ (Blum–Kalai–
Wasserman). Over $\mathbb{F}_{2^n}$ with $r \ll 2^n$ the distance is $1 - r/2^n$. A conjecture
worth testing, specific to this library: **the same bits are easier to learn when the target is
structured over a large field**. A map $\mathbb{F}_2^{nk} \to \mathbb{F}_2^n$ that is
$\mathbb{F}_{2^n}$-affine in $k$ field variables comes from a class of $2^{n(k+1)}$ functions;
the $\mathbb{F}_2$-affine maps number $2^{n(nk+1)}$.

**Gradient methods do not see parities.** Shalev-Shwartz–Shamir–Shammah show that the gradient
of a loss at any parameter is almost independent of which random parity is the target
(variance $\le G(w)^2/2^d$, Theorem 1 and Section 2), while Gaussian elimination learns a
noiseless parity from about $d$ samples. Over finite fields the learner to compare against is
algebraic.

## The subfield lattice as an Occam ordering

For $d \mid n$ call a function $f : \mathbb{F}_{2^n}^k \to \mathbb{F}_{2^n}$ **defined over
$\mathbb{F}_{2^d}$** if it commutes with the Frobenius power $\phi_d(x) = x^{2^d}$ (applied
coordinatewise).

**Lemma.** $f$ is defined over $\mathbb{F}_{2^d}$ iff its reduced polynomial has all coefficients
in $\mathbb{F}_{2^d}$.
*Proof.* If $f = \sum_\alpha c_\alpha x^\alpha$ then $\phi_d(f(x)) = \sum_\alpha c_\alpha^{2^d}
\phi_d(x)^\alpha$, so coefficients in $\mathbb{F}_{2^d}$ give $\phi_d \circ f = f \circ \phi_d$.
Conversely, $\phi_d \circ f \circ \phi_d^{-1}$ has reduced polynomial
$\sum_\alpha c_\alpha^{2^d} x^\alpha$; if it equals $f$, uniqueness of reduced polynomials gives
$c_\alpha = c_\alpha^{2^d}$, i.e. $c_\alpha \in \mathbb{F}_{2^d}$. $\square$
(Checks, item 6: both sets have $(2^d)^{2^{nk}}$ elements for $k = 1$ and
$(n, d) = (4,2), (6,2), (6,3), (8,4)$.)

So $H_d = \{h \in P(k, r) : \text{defined over } \mathbb{F}_{2^d}\}$ has $2^{dN}$ elements
instead of $2^{nN}$, and the $\ln|H|$ term of the sample bounds above shrinks by the factor
$d/n$. The classes are
nested along the **divisor lattice** of $n$: $H_d \subseteq H_{d'}$ iff $d \mid d'$.
Learning within $H_d$ is still Gaussian elimination (write each equation over
$\mathbb{F}_{2^n}$ as $n/d$ equations over $\mathbb{F}_{2^d}$).

The same idea grades the $\mathbb{F}_2$-linear layers of a network. An $\mathbb{F}_2$-linear map
of $\mathbb{F}_{2^n}$ is $L(x) = \sum_{i<n} a_i x^{2^i}$, and $L$ is $\mathbb{F}_{2^d}$-linear iff
$a_i = 0$ whenever $d \nmid i$ (compare coefficients of $L(cx) = cL(x)$ for $c \in
\mathbb{F}_{2^d}$). The $\mathbb{F}_{2^d}$-linear maps form a class of $2^{n \cdot n/d}$ maps,
from $2^n$ ($\mathbb{F}_{2^n}$-linear, $d = n$) to $2^{n^2}$ (all bit matrices, $d = 1$).

**Structural risk minimization over a lattice.** Search the classes from small to large in the
divisor order (or weight them by $2^{-dN}$) and return the first consistent hypothesis. What is
specific to this repository is that $\mathbf{On}_2$ provides every $\mathbb{F}_{2^n}$ with all its
subfields and inclusions without any choice, so the ordering is canonical uniformly in $n$; with
an arbitrary polynomial basis the classes exist too, but the embeddings between them are choices.

## Results of R4 (2026-12-15)

> Code: `research/finite_learning/` (Julia environment): `FiniteLearning.jl` (the learners, on
> FiniteFieldArithmetic.jl's nimber fields `GF256` and `GF2_16`), tests `test_r4.jl` (written
> first; JET `@test_opt` on the hot paths), driver `r4_experiment.jl`, benchmark
> `bench_solve.jl`; raw data `results/r4_raw.csv` (2 112 runs, about 14 min), table
> `results/r4_summary.md`. Julia 1.13.1 from `nix develop .#julia`, 4 cores reported as
> `graniterapids`. A first run in Python (git history, commit `3e751b5`) gave the same
> conclusions; the differences are listed under the observations.

**Setup.** Targets $f : \mathbb{F}_{2^n}^k \to \mathbb{F}_{2^n}$, affine ($r = 1$) or quadratic
($r = 2$) over $\mathbb{F}_{2^n}$ with uniform random coefficients; $n \in \{8, 16\}$,
$k \in \{1, 2, 4\}$; $m \in \{2, 4, \dots, 4096\}$ uniform training inputs; label noise
$\eta \in \{0, 0.1\}$ (a label replaced by a different random element); 3 seeds (2 for RDA and
the network, at $m \in \{64, 256, 1024, 4096\}$). Accuracy: fraction of 1000 fresh inputs whose
output element is exactly right. Learners:

- **field**: Gaussian elimination over $\mathbb{F}_{2^n}$ on the $N = \binom{k+r}{r}$ monomials;
  with noise, RANSAC (solves on random $N$-subsets, best agreement; $\le$ 2000 trials, 5 s);
- **bits**: the same over $\mathbb{F}_2$ on the bit encoding: the $N_2 = \sum_{j \le r}\binom{nk}{j}$
  $\mathbb{F}_2$-monomials of degree $\le r$ (a field polynomial of degree $r$ has $\mathbb{F}_2$-degree
  $\le r$), all $n$ output bits at once, same RANSAC;
- **rda**: reverse derivative ascent (Wilson–Zanasi, Definitions 23–24) on the same features,
  20 epochs;
- **mlp**: a ReLU network $2 \times 256$ on the input bits, $n$ sigmoid outputs, Adam,
  $\le$ 300 epochs or 10 s.

Both algebraic learners are given the correct degree; the difference between them is only the
size of the class, $\log_2 |H| = nN$ versus $nN_2$.

**$m^*$ = least $m$ on the grid with accuracy 1.000 for every seed** (excerpt; all 96 rows in
`results/r4_summary.md`):

| $n$ | $k$ | target | $N$ | $N_2$ | field, $\eta = 0$ | bits, $\eta = 0$ | field, $\eta = 0.1$ | bits, $\eta = 0.1$ |
|---|---|---|---|---|---|---|---|---|
| 8 | 2 | quadratic | 6 | 137 | 8 | 128 | 16 | > 4096 (acc 0.04) |
| 8 | 4 | affine | 5 | 33 | 8 | 64 | 8 | 64 |
| 8 | 4 | quadratic | 15 | 529 | 16 | 512 | 32 | > 4096 (acc 0.005) |
| 16 | 1 | quadratic | 3 | 137 | 4 | 32 | 8 | > 4096 (acc 0.03) |
| 16 | 4 | affine | 5 | 65 | 8 | 128 | 8 | > 4096 (acc 0.51) |
| 16 | 4 | quadratic | 15 | 2081 | 16 | 2048 | 32 | > 4096 (acc 0.000) |

Observations (all from `results/r4_summary.md` and `r4_raw.csv`):

1. **The counting prediction holds.** The field learner reaches exactness at the first grid point
   $\ge N$ (every configuration, clean data); the bit learner needs on the order of $N_2$, a
   factor $\approx n$ more for affine and up to 128 times more for quadratic targets
   ($n = 16$, $k = 4$: 16 versus 2048 samples). The bit learner sometimes succeeds slightly below
   $N_2$ (e.g. $k = 1$ quadratic, 32 for $N_2 = 137$): a univariate quadratic is
   $\mathbb{F}_2$-affine ($x^2$ is $\mathbb{F}_2$-linear), and the solver sets free variables to
   0 after pivoting low-degree monomials first, an implicit Occam bias.
2. **Noise turns the gap qualitative.** With $\eta = 0.1$ the field learner is exact in all 12
   noisy configurations by $m = 32$. The bit learner fails on 5 of the 6 quadratic targets at
   $m = 4096$ (a minimal clean subset of $N_2 \ge 137$ rows is too rare for RANSAC at these
   budgets); the exception is the smallest, $n = 8$, $k = 1$, $N_2 = 37$ ($m^* = 512$). On the
   affine targets it succeeds up to $N_2 = 33$ and fails at $N_2 = 65$ ($n = 16$, $k = 4$:
   accuracy 0.51 at $m = 4096$). This is the parity-with-noise/Reed–Solomon contrast of the
   section above, measured.
3. **Identification is all or nothing over the field.** Of 864 field runs, none had accuracy
   strictly between 0.05 and 1; the bit learner had 54 (some output bits right, others not).
   Accuracy 1.000 on 1000 test points certifies exact identification with overwhelming
   probability: a wrong field hypothesis errs on $\ge 1 - 2/256$ of inputs (Schwartz–Zippel),
   a wrong bit hypothesis of $\mathbb{F}_2$-degree $\le 2$ on $\ge 1/4$ (minimum distance of the
   Reed–Muller code $\mathrm{RM}(2, nk)$, a fact not re-proved here).
4. **The generic learners fail at these budgets.** RDA is exact only for $n = 8$, $k = 1$,
   affine, clean ($m^* = 256$), and at most 0.37 accurate everywhere else. The network reaches
   1.000 only for $n = 8$, $k = 1$, where $m = 4096$ covers all 256 inputs (memorization), and
   is below 0.05 for every $k \ge 2$. Neither was tuned (one architecture, one learning rate,
   fixed epoch and time limits), so this bounds these runs, not the methods.
5. **Time.** The field learner solves the largest clean case ($n = 16$, $k = 4$, quadratic,
   $m = 4096$) in 0.6 ms, the bit learner in 0.19 s (Python: 9.7 ms and 0.43 s).
6. **Julia versus Python run.** Same conclusions; $m^*$ differs in 8 of the 96 rows, all noisy or
   RDA (different random streams; RANSAC is randomized and time-limited): five by one grid
   step, RDA by two ($64 \to 256$), and two noisy bit results flipped: $n = 8$, $k = 1$ quadratic now succeeds ($m^* = 512$, Python:
   failed) and $n = 16$, $k = 4$ affine now fails (Python: $m^* = 4096$). Both sit at the edge
   of the RANSAC budget, so neither is a stable result.
7. **The GF(2) specialisation.** `bit_solve` (rows packed in `UInt64` words) agrees with the
   generic `field_solve` on the package's `GF2` (test) and is faster from about 500 columns:
   best of three, $m \times N$ = $150 \times 137$: 1.3×, $600 \times 529$: 3.3×,
   $1100 \times 1000$: 4.8× (`bench_solve.jl`). It pays only for the largest R4 configurations.

**Verdict on the conjecture** "the same bits are easier to learn when the target is structured
over a large field": supported in this experiment, by the margin the counting bound predicts
on clean data, and qualitatively under 10 % noise. Not shown: that it holds for other noise
models, other target classes, or against tuned generic learners; that the structure can be
*found* when the field structure is unknown (here the learner is told it).

**Not checked:** RANSAC with non-minimal subsets; seeds beyond 3; tuned generic learners;
$n = 32$; repeated timings (single runs, except `bench_solve.jl`).

## Results of R5 (2026-12-15)

> Code: `research/finite_learning/SubfieldLattice.jl` (the learners), tests `test_r5.jl` (written
> first; JET `@test_opt` on `subfield_solve`), driver `r5_experiment.jl` (40 seeds per
> configuration, 142 600 runs, 17 s); results `results/r5_rates.csv` (successes per sample size)
> and `results/r5_summary.md` (thresholds). Fields `nim_field(12)` (divisor lattice
> $1, 2, 3, 4, 6, 12$, so the rank encoding of ADR-0005 is exercised) and `GF2_16`; the subfield
> bases and random subfield elements come from `DynNim` (J11): the rank basis of
> $\mathbb{F}_{2^d}$ carried into $\mathbb{F}_{2^n}$ by the inclusion of $\mathbf{On}_2$.

**Setup A (polynomials).** Targets of degree $\le 2$ in $k = 2, 3, 4$ variables ($N = 6, 10, 15$
monomials) whose coefficients are uniform in $\mathbb{F}_{2^d}$, for every $d \mid n$, the
learner not told $d$. Learners: `fixed` (Gaussian elimination over $\mathbb{F}_{2^n}$, free
variables 0), `fixed_unique` (the same, accepted only if the solution is unique), `oracle`
(told $d$: $N$ unknowns in $\mathbb{F}_{2^d}$, i.e. $dN$ unknown bits and $n$ bit equations per
sample, solved over $\mathbb{F}_2$), `srm` (classes $H_d$ by increasing $d$, the first
consistent), `srm_unique` (the first with a consistent *and unique* solution). Success: the
hypothesis equals the target. Prediction from counting: $\lceil dN/n \rceil$ samples for $H_d$,
$N$ for the fixed class.

**Setup B (layers).** $\mathbb{F}_{2^d}$-linear maps $L(x) = \sum_l a_l x^{2^{dl}}$, $a_l$ uniform in
$\mathbb{F}_{2^n}$ ($n/d$ unknowns). Fixed class: all $\mathbb{F}_2$-linear maps ($n$ unknowns);
SRM by class size $2^{n \cdot n/d}$, i.e. from the largest $d$ down. Prediction: $n/d$ samples
against $n$.

Observations (`results/r5_summary.md`, $m_{90}$ = the smallest $m$ with success rate $\ge 0.9$):

1. **The counting prediction holds exactly for polynomials.** $m_{90}$ of `srm_unique` equals
   $\lceil dN/n \rceil$ in 30 of 33 configurations and exceeds it by one in 3; `fixed_unique`
   needs exactly $N$ in all 33. The sample gain is therefore $N / \lceil dN/n \rceil$: the
   factor $n/d$ of the bound whenever $dN/n$ is an integer (e.g. $n = 12$, $N = 15$, $d = 4$:
   15 against 5), less where the ceiling bites (one sample carries $n$ bits, so $d = 1$ with
   $N = 6$ still needs one sample, gain 6 rather than 12).
2. **Not knowing $d$ costs nothing at the threshold.** `srm` and `srm_unique` reach the same
   $m_{50}$ and $m_{90}$ as `oracle` in every configuration except one (`srm_unique`, $n = 16$,
   $k = 4$, $d = 1$: $m_{90} = 2$ against 1). Below the threshold SRM returns a wrong class
   (consistent because underdetermined): 0–280 runs per configuration for `srm`, fewer for
   `srm_unique`, which declines underdetermined classes.
3. **Layers: gain about $d$.** For $\mathbb{F}_{2^d}$-linear targets `oracle` and `srm_unique`
   reach $m_{90}$ within 0–4 of $n/d$ (11 configurations), `fixed_unique` within 2–5 of $n$.
   The excess is the probability that $m$ random points span $\mathbb{F}_{2^n}$ over
   $\mathbb{F}_{2^d}$ (for $d = 1$: $\prod_{i=0}^{n-1}(1 - 2^{i-m})$, about 0.77 at $m = n + 2$; an ad hoc
   check of 2 000 draws gave 0.75–0.80, script not kept), not a property of the learner. Plain `fixed` (free variables 0) succeeds below
   $n$ on these sparse targets (e.g. $d = n$: one sample), the same implicit Occam bias as in R4,
   observation 1.
4. **Where On₂ enters.** Only through the subfield bases and inclusions, which make the classes
   $H_d$ and their nesting canonical for every $d \mid n$, $n = 12$ included. A polynomial-basis
   field would give the same sample counts with chosen embeddings; the experiment does not
   compare the two.

**Verdict on R5** ("does SRM over the divisor lattice beat a fixed class, and is the gain the $d/n$
of the counting bound?"): yes on noiseless data, by $N/\lceil dN/n\rceil$ samples for
polynomial classes (the bound's $n/d$ up to rounding) and by about $d$ for linearized layers, and
the learner does not need to know $d$. Not shown: noise (no RANSAC/decoding variant was run),
targets *near* a subfield class, larger $n$, or a benefit for the generic learners of R4.

## Rational decoding (R9, 2026-12-17)

> Code: `research/finite_learning/RationalDecoding.jl` (`cleared_solve`, `canonical`,
> `orbit_mass`, `rational_solve`, `rational_srm_solve`, the targets `random_rational`, `mobius`);
> tests in `research/finite_learning/test_r6.jl` (R9 part; JET on `orbit_mass`, `canonical`,
> `rational_eval`). The thresholds and runtimes over the divisor lattice are measured in R10, not
> here.
> mathlib: [`Polynomial.eq_zero_of_natDegree_lt_card_of_eval_eq_zero'`](https://leanprover-community.github.io/mathlib4_docs/Mathlib/Algebra/Polynomial/Roots.html#Polynomial.eq_zero_of_natDegree_lt_card_of_eval_eq_zero'),
> [`Polynomial.aeval_algHom_apply`](https://leanprover-community.github.io/mathlib4_docs/Mathlib/Algebra/Polynomial/AlgebraMap.html#Polynomial.aeval_algHom_apply),
> [`FiniteField.frobeniusAlgHom`](https://leanprover-community.github.io/mathlib4_docs/Mathlib/FieldTheory/Finite/Basic.html#FiniteField.frobeniusAlgHom).
> Lean: nothing of ours (the argument below is not formalized).
> Julia: `FieldPoly`, `gcd`, `monic` (J16, `src/polynomial.md`), `frobenius` (J13).

**The class.** For $d \mid n$ and degree bounds $(r_1, r_2)$, the hypotheses are the functions
$x \mapsto P(x)/Q(x)$ on $\mathbb{F}_{2^n}$ with $P, Q \in \mathbb{F}_{2^d}[X]$, $\deg P \le r_1$,
$\deg Q \le r_2$, $Q \ne 0$. One inversion layer over $\mathbb{F}_{2^d}$ is such a map: the Möbius
map $c_2(c_1x + b_1)^{-1} + b_2$ reduces to
$\bigl(b_2 x + (b_2b_1 + c_2)/c_1\bigr) / \bigl(x + b_1/c_1\bigr)$, class $(1, 1)$, although as a
polynomial function it has degree $2^n - 2$.

**Clearing denominators.** $y = P(x)/Q(x)$ becomes the equation $y\,Q(x) + P(x) = 0$, homogeneous
and linear in the $r_1 + r_2 + 2$ coefficients. Over the rank basis of $\mathbb{F}_{2^d}$ each
coefficient is $d$ unknown bits and each sample $n$ equations over $\mathbb{F}_2$, as in R5's
`subfield_solve`. The scaling is fixed by setting the top coefficient $q_J$ of $Q$ to $1$, for
$J = r_2, r_2 - 1, \dots$ until the system is consistent; the system is solved with `bit_solve`.
The solution is reduced by $\gcd(P, Q)$ and $Q$ made monic (`canonical`), one representative of
each element of $\mathbb{F}_{2^d}(X)$ (the categorical remark in `src/polynomial.md`).

**Poles.** With $\sigma(0) = 0$ a target has a value at a pole $x_0$ ($Q(x_0) = 0$; for the Möbius
map $f(x_0) = b_2$), but the cleared equation there reads $P(x_0) = 0$, false when $P$ and $Q$ are
coprime. Two models: *strict*, every sample satisfies $y\,Q(x) = P(x)$; *with poles*, every sample
satisfies it or is a root of $Q$ (`consistent`). Three ways to handle pole samples
(`rational_solve`, keyword `poles`):

- `:none` solves the strict system. A pole alone can admit an uncertified constant (R10 regression test).
- `:clear`, the system for $(PQ, Q^2)$, degrees $(r_1 + r_2, 2r_2)$. $y\,Q^2 = PQ$ holds at every
  sample, poles included, so the true pair is a solution; reduction by the gcd gives back $P/Q$.
  Deterministic; costs $r_1 + 2r_2 + 1$ extra coefficients, i.e. more unknowns.
- `:ransac`, strict solutions on random subsets of `ransac_size` samples, the one with the most
  agreeing samples refitted on them, then checked against the model with poles.

**Certificates.** Let `orbit_mass(S, d)` be the number of points of the union of the orbits of
$S$ under the Frobenius $x \mapsto x^{2^d}$; a sample of degree $n$ over $\mathbb{F}_2$ contributes
$n/d$ points.

*Claim.* Let $(P, Q)$ be reduced, of class $(d, r_1, r_2)$, consistent with the data, and $S$ the
samples with $Q(x) \ne 0$. (a) Strict model: if `orbit_mass(S, d)` $> r_1 + r_2$, every strictly
consistent hypothesis of the class is the same function as $P/Q$ off the common poles, and has the
same reduced form. (b) With poles: the same holds for every consistent hypothesis if
`orbit_mass(S, d)` $> r_1 + 2r_2$.

*Proof.* Let $(P', Q')$ be another hypothesis of the class and $D = P'Q - PQ'$, of degree
$\le r_1 + r_2$ with coefficients in $\mathbb{F}_{2^d}$. At a sample in $S$ where also
$Q'(x) \ne 0$, both equations give $P'(x) = y\,Q'(x)$ and $P(x) = y\,Q(x)$, hence $D(x) = 0$; in
the strict model this holds at every sample of $S$ even when $Q'(x) = 0$ (then $P'(x) = 0$). A
polynomial with coefficients in $\mathbb{F}_{2^d}$ commutes with the Frobenius over
$\mathbb{F}_{2^d}$ (`aeval_algHom_apply` with `frobeniusAlgHom`), so $D$ vanishes on the orbits of
those samples. In (a) these are all of $S$'s orbits, more than $\deg D$ points, so $D = 0$
(`eq_zero_of_natDegree_lt_card_of_eval_eq_zero'`), i.e. $P'/Q' = P/Q$ in $\mathbb{F}_{2^d}(X)$. In
(b), $Q'$ has coefficients in $\mathbb{F}_{2^d}$ too, so its roots are whole orbits, of total size
$\le \deg Q' \le r_2$; removing them leaves more than $r_1 + r_2$ points. $\square$

The same argument with $(P', Q')$ any solution of the solver's system shows that the solver
returns the target once the regular samples are numerous enough: `:none` when their orbit mass
exceeds $r_1 + r_2$, `:clear` when it exceeds $r_1 + 2r_2$ (then $\deg(P'Q - PQ') \le r_1 + 2r_2$).

**The counting bound.** For samples with full orbits, (a) needs $m \cdot n/d > r_1 + r_2$, i.e.
$m \ge \lfloor d(r_1 + r_2)/n \rfloor + 1 = \lceil d(r_1 + r_2 + 1)/n \rceil$ (as $d \mid n$): the
counting bound of the backlog (degrees of freedom $r_1 + r_2 + 1$ after scaling) is exactly the
uniqueness threshold. Allowing poles costs $r_2$ more points of mass,
$m \ge \lfloor d(r_1 + 2r_2)/n \rfloor + 1$. For a Möbius layer over $\mathbb{F}_{16}$ in
$\mathbb{F}_{2^{12}}$ that is one sample (strict) or two (with poles), against $2^{12} - 1$
coefficients for the same map as a polynomial function.

**SRM.** `rational_srm_solve` tries $d \mid n$ in ascending order and returns the first class with a
certified hypothesis. If the target's smallest class is $d_0$ and the sample has more than
$r_1 + 2r_2$ distinct target-regular points (orbit mass at least that in every class), a certified answer in a
class $d'$ is the target: both lie in the class $\operatorname{lcm}(d', d_0)$, where the claim
applies. So SRM returns exactly $d_0$ and the target (tested).
At a Möbius pole the network returns $b_2$, the linear coefficient of the reduced numerator
with monic denominator. `rational_eval` returns zero there. The R10 driver restores $b_2$.
The R10 regression in `test_r6.jl` shows why regularity matters. For $1/x+1$ on inputs
$0,1,2,3$ in GF(16), the three regular points give mass three at $d=4$, below the required four.

**Tested** (`test_r6.jl`, fields `nim_field(6)`, `GF256`, `nim_field(12)`, `GF2_16`, $d$ proper
divisors): the canonical form; the Möbius reduction and its pole value $b_2$; `orbit_mass` (the
orbits partition $F$; a single orbit has size $\deg(x)/\gcd(\deg(x), d)$); for random targets of
classes $(1,1), (2,2), (2,1), (1,2)$ and every $m$ from 1 to $r_1 + 2r_2 + 1$: every returned
hypothesis is consistent and reduced, none is certified while $m \cdot n/d$ does not exceed the
bound, every certified one
is the target, and above the bound with full orbits all three modes return the target. With a
pole sampled (Möbius, and degree $(2,2)$ with all roots of $Q$ in $F$ sampled): `:none` fails,
`:clear` and `:ransac` return the target. SRM returns the smallest class and predicts held-out
points; $x^3 + 1$ is in no class $(1, 1)$.

**Not checked in R9:** sample sizes between the counting bound and these sufficient conditions
(measured on powers of two in R10 below); noise other than poles; `DynNim` and Conway fields
(`subfield_basis` and `random_over` are rank encoded); depth $\ge 2$ (measured in R10 below).

## Results of R10 (2026-12-17)

> Code: `research/finite_learning/R10.jl`, `RationalDecoding.jl`, `EvolutionSearch.jl`, driver
> `r6_experiment.jl` (`julia -t 8 --project=research/finite_learning research/finite_learning/r6_experiment.jl`,
> Julia 1.13.1), protocol `r6_protocol.md`, regression tests in `test_r6.jl`; raw data
> `results/r6_rates.csv` (14 960 rows) and table `results/r6_summary.md`. (The `r6_*` filenames
> follow the round's task list pending the open naming decision in [[Backlog - Research]].)

**Setup.** Fields `nim_field(12)` ($d \in \{1, 2, 3, 4, 6, 12\}$) and `GF2_16`
($d \in \{1, 2, 4, 8, 16\}$): 11 $(n, d)$ pairs $\times$ 10 seeded targets = 110 trials per target
family. Nested uniform samples without replacement at $m \in \{2, 4, 8, 16, 32, 64, 128, 256\}$,
shared across learners. Every learned map is checked **exhaustively** over all $2^n$ elements of
$F$, including poles (`exact`), alongside training agreement (`fit`). Four target families:

- **Setup A — one-layer rational targets over $\mathbb{F}_{2^d}$:** `mobius`
  ($c_2(c_1 x + b_1)^{-1} + b_2$ with $c_1, c_2 \ne 0$, returning $b_2$ at the pole; class
  $(1, 1)$) and `quadratic` (reduced $P(x)/Q(x)$ with monic $Q$, $\deg P, \deg Q \le 2$,
  returning $0$ at poles; class $(2, 2)$).
- **Setup B — depth-2 SPN targets** $f(x) = \sigma(A_2 \sigma(A_1 x + b_1) + b_2)$ with
  $\sigma(0) = 0$: `structured` ($A_i(x) = c_i x + b_i$ over $\mathbb{F}_{2^d}$, $c_1, c_2 \ne 0$)
  and `generic` (two invertible $\mathbb{F}_2$-affine layers with arbitrary shifts; $d$ indexes
  only the fixed solver and trial block).

Learners: `poly` (unique polynomial SRM of degree 1 for `mobius`, 2 otherwise), `fixed`
(`rational_solve` at $d$ with `poles = :clear`, accepting uncertified fits), `lattice` (certified
`rational_srm_solve` with `poles = :clear`), `es` (R11 $(1 + \lambda)$ ES, $\lambda = 16$,
Hamming loss, neutral acceptance, up to 1024 offspring/fit), and on `structured` also `corrected`
(the same `lattice` fit with the inner-zero prediction rule below).

**Exhaustive recovery at $m = 256$** (`results/r6_summary.md` and `r6_rates.csv`):

| target family | `poly` | `fixed` | `lattice` | `es` | `corrected` |
|---|---:|---:|---:|---:|---:|
| `mobius` (Setup A) | 0 / 110 | 110 / 110 | 110 / 110 | 0 / 110 | — |
| `quadratic` (Setup A) | 0 / 110 | 110 / 110 | 110 / 110 | 0 / 110 | — |
| `structured` (Setup B) | 22 / 110 | 22 / 110 | 22 / 110 | 0 / 110 | 106 / 110 |
| `generic` (Setup B) | 0 / 110 | 0 / 110 | 0 / 110 | 0 / 110 | — |

**Thresholds against the R9 counting bounds.** Let
$m_{\text{strict}} = \lceil d(r_1 + r_2 + 1)/n \rceil$ and
$m_{\text{poles}} = \lfloor d(r_1 + 2r_2)/n \rfloor + 1$ be the R9 orbit-mass bounds for full
orbits. Across all 11 $(n, d)$ cells of Setup A (`mobius` $(1, 1)$ and `quadratic` $(2, 2)$),
`fixed` and `lattice` reach the **same** $m_{50} = m_{90}$ in every cell, equal in every single
case to the first power-of-two grid point $\ge m_{\text{poles}}$. On `structured`, `corrected`
matches the `quadratic` $m_{50} = m_{90}$ thresholds in every cell, whereas uncorrected `fixed`
and `lattice` fail $m_{90}$ in every cell (missing the inner zero whenever $b_2 \ne 0$):

| $n$ | $d$ | `mobius` $m_{\text{strict}} / m_{\text{poles}}$ | `mobius` $m_{50} = m_{90}$ | `mobius` med. µs ($m = 256$, fixed / lattice) | `quadratic` $m_{\text{strict}} / m_{\text{poles}}$ | `quadratic` $m_{50} = m_{90}$ | `quadratic` med. µs ($m = 256$, fixed / lattice) |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 12 | 1 | 1 / 1 | 2 | 624 / 588 | 1 / 1 | 2 | 766 / 737 |
| 12 | 2 | 1 / 1 | 2 | 611 / 881 | 1 / 2 | 2 | 854 / 1 729 |
| 12 | 3 | 1 / 1 | 2 | 716 / 1 568 | 2 / 2 | 2 | 1 040 / 3 714 |
| 12 | 4 | 1 / 2 | 2 | 781 / 2 532 | 2 / 3 | 4 | 1 228 / 6 856 |
| 12 | 6 | 2 / 2 | 2 | 872 / 3 828 | 3 / 4 | 4 | 1 496 / 11 683 |
| 12 | 12 | 3 / 4 | 4 | 1 489 / 6 189 | 5 / 7 | 8 | 2 928 / 17 579 |
| 16 | 1 | 1 / 1 | 2 | 237 / 205 | 1 / 1 | 2 | 381 / 349 |
| 16 | 2 | 1 / 1 | 2 | 320 / 658 | 1 / 1 | 2 | 662 / 1 829 |
| 16 | 4 | 1 / 1 | 2 | 655 / 1 742 | 2 / 2 | 2 | 1 235 / 4 826 |
| 16 | 8 | 2 / 2 | 2 | 1 216 / 3 944 | 3 / 4 | 4 | 2 452 / 10 924 |
| 16 | 16 | 3 / 4 | 4 | 2 584 / 8 300 | 5 / 7 | 8 | 4 900 / 23 555 |

Observations (`results/r6_summary.md` and `r6_rates.csv`):

1. **Setup A matches the R9 bounds with zero lattice penalty.** Both `fixed` and `lattice` solve
   89/110 `mobius` trials already at $m = 2$ (all 20 misses at $d = n$, where $m_{\text{strict}} = 3$,
   plus 1 trial at $(12, 6)$) and **110/110** by $m = 4$. On `quadratic` both solve 60/110 at
   $m = 2$, 90/110 at $m = 4$, and **110/110** by $m = 8$. Unknown $d$ costs no extra samples on
   the power-of-two grid; at $m = 256$, `lattice` returns $h \le d$ in all 220/220 Setup A trials
   ($h = d$ in 108/110 `mobius` and 110/110 `quadratic`, the 2 smaller values being targets whose
   random draw landed in a proper subfield of $\mathbb{F}_{2^d}$). Both `poly` and `es` score
   **0/110** on both targets at every sample size.
2. **Pole handling and the depth-2 inner-zero exception (`structured`).** Writing
   $u = c_1 x + b_1$, a structured depth-2 target satisfies
   $$f(x) = \sigma\!\bigl(c_2 \sigma(u) + b_2\bigr) = \frac{u}{c_2 + b_2 u} \qquad (u \ne 0),$$
   which is a degree-$(1, 1)$ rational function over $\mathbb{F}_{2^d}$.
   - When $b_2 = 0$, $f(x) = c_2^{-1} u$ is affine everywhere including $u = 0$; this matches the
     exact **22/110** trials recovered by `poly`, `fixed`, and `lattice` alike at $m = 256$ (5, 3,
     2, 1 at $n = 12$, $d = 1, 2, 3, 4$, and 6, 5 at $n = 16$, $d = 1, 2$; `r6_rates.csv` records
     recovery rather than $b_2$ directly).
   - When $b_2 \ne 0$ (the remaining **88/110** trials), the inner zero $u = 0$ ($x_0 = b_1/c_1$)
     evaluates to $\sigma(b_2) = b_2^{-1}$, whereas the reduced fraction $u/(c_2 + b_2 u)$
     evaluates to $0$—a single-point discontinuity at a root of the *numerator*, not a pole of the
     denominator. Thus `fixed` and `lattice` fit 106/110 samples at $m = 256$ yet fail exhaustive
     exactness on all 88 trials with $b_2 \ne 0$.
   - The `corrected` predictor returns the leading-coefficient ratio
     $\operatorname{lc}(P)/\operatorname{lc}(Q) = b_2^{-1}$ when $P(x) = 0$ (for
     $\deg P = \deg Q = 1$). It reaches **110/110 exact** at $m = 8, 16, 32, 64$ (same
     $m_{50} = m_{90}$ thresholds as `quadratic`), then **falls** to **108/110** at $m = 128$ and
     **106/110** at $m = 256$. In **4 of 4** failures at $m = 256$ (and 2 of 2 at $m = 128$, all
     on `nim_field(12)` where $256/4096 = 6.25\%$), the training sample contained $x_0$: because
     `poles = :clear` solves for $(PQ, Q^2)$, it absorbs zeroes of $Q$ (poles) but *not* a
     nonzero value at a root of $P$, causing `lattice` to abstain (`h = 0`).
3. **The depth-2 generic wall.** On `generic` depth-2 targets, `poly`, `fixed`, `lattice`, and
   `es` all score **0/110 exact** at every $m \in \{2, \dots, 256\}$ (and 0/110 fit for `fixed`,
   `lattice`, and `es` at every $m$; `poly` fits 1 underdetermined trial at $m = 2$ and 0/110 for
   $m \ge 4$). Writing $u = A_1(x)$, an $\mathbb{F}_2$-linear second layer
   $A_2(z) = \sum_{j=0}^{n-1} \alpha_j z^{2^j}$ combines distinct Frobenius powers of $u^{-1}$.
   Because every denominator $u^{2^j}$ is a power of the same $u$, their least common denominator
   is $u^{2^J}$ (where $J$ is the highest index with $\alpha_J \ne 0$, up to $J = n - 1$), giving
   $$f(x) = \sigma\!\bigl(A_2(\sigma(u)) + b_2\bigr) = \frac{u^{2^J}}{b_2 u^{2^J} + \sum_{j=0}^{J} \alpha_j u^{2^J - 2^j}}$$
   off zeros of $u$ and the denominator—already formal degree $2^J$ (up to $2^{n-1}$) in $u$
   alone, where $u = A_1(x) = \sum_{i=0}^{n-1} \beta_i x^{2^i} + b_1$ is itself a linearized
   polynomial of degree up to $2^{n-1}$ in $x$. Consistent with that formal degree growth (no
   general degree lower bound is proved here), none of the 110 sampled generic targets was fit by
   any tested degree-$(2, 2)$ rational or polynomial solver for $m \ge 4$.
4. **Runtimes** (from `r6_rates.csv`, measured after warmup under 8-thread concurrent load).
   Near the recovery threshold ($m = 8$), pooled trial medians across Setup A and `structured` are
   26–35 µs for `fixed`, 51–126 µs for `lattice`, 53–78 µs for `poly`, and 170–249 µs for `es`.
   At $m = 256$, per-cell medians are 0.24–2.58 ms (`mobius`) and 0.38–4.90 ms (`quadratic`) for
   `fixed`, and 0.20–8.30 ms (`mobius`) and 0.35–23.55 ms (`quadratic`) for `lattice`, growing with
   $d$ as SRM tests smaller divisors before certifying at $d$. On `generic` at $m = 256$—where no
   divisor succeeds and SRM exhausts the whole divisor lattice—`lattice` takes 26.5–48.6 ms per
   cell median (pooled median 38.2 ms) against 1.9–2.8 ms for `poly` and 9.0–13.5 ms for `es`.

**Not checked in R10:** `poles = :ransac` on the R10 grid (in particular, whether sample-level
RANSAC recovers the 4 `structured` trials whose training sample hit the inner zero); sample sizes
between consecutive powers of two; noise beyond poles and inner zeros; ES budgets above 1024
offspring; depth $\ge 3$; Conway fields and `DynNim`.

## What is new and what is not

Everything above except the lattice ordering is textbook coding theory or learning theory,
restated for this repository. Open, and worth an R-item each:

1. **The large-field conjecture** (R4, done: see *Results of R4* above). At $n = 8, 16$, compare sample counts and running times for
   learning $\mathbb{F}_{2^n}$-affine and low-degree targets with (a) the algebraic learner over
   $\mathbb{F}_{2^n}$, (b) the same learner over $\mathbb{F}_2$ on the bit encoding, (c) reverse
   derivative ascent, (d) a small neural network. Expectation: (a) needs about $N$ samples, the
   others far more.
2. **The lattice prior** (R5, done: see *Results of R5* above). Does SRM over the divisor
   lattice beat a fixed class when the target is defined over an unknown subfield, and is the
   gain the $d/n$ of the counting bound?
3. **Beyond polynomial classes (answered by R7–R11).** Networks of $\mathbb{F}_2$-affine layers
   and inversion express functions of very high degree (inversion has reduced polynomial degree
   $2^n - 2$). Is there a parametrized class with that expressivity whose learning still reduces
   to decoding? This round establishes a three-regime boundary:
   - **Polynomial classes (R4, R5) $\to$ Reed–Muller / Reed–Solomon codes.** Low-degree polynomial
     maps over $\mathbb{F}_{2^d} \subseteq \mathbb{F}_{2^n}$ are learned by Gaussian elimination
     with divisor-lattice SRM in $\lceil dN/n \rceil$ clean samples (R5), and by algebraic
     decoding under noise (R4). Controlled-degree activations—transverse gates and norm readouts
     (R8, [[Subfield-guided learning]])—keep depth-$t$ networks inside low-order Reed–Muller
     classes, trading away bijectivity and SPN expressivity to remain decodable.
   - **Unmixed one-layer rational maps (R9, R10) $\to$ linear algebra after clearing
     denominators.** Rational maps $P(x)/Q(x)$ over $\mathbb{F}_{2^d}$—including one inversion
     layer (Möbius, reduced polynomial degree $2^n - 2$) and even depth-2 $\mathbb{F}_{2^d}$-structured
     layers (which collapse to $u/(c_2 + b_2 u)$ off the single inner zero $u = 0$)—still reduce
     to linear algebra via $y\,Q(x) + P(x) = 0$. Over the divisor lattice, certified rational SRM
     recovers exact functions near $\lceil d(r_1 + r_2 + 1)/n \rceil$ non-pole samples
     ($\lfloor d(r_1 + 2r_2)/n \rfloor + 1$ with deterministic pole clearing; R10: 220/220 exact on
     Setup A by $m = 8$). High polynomial degree alone is therefore not the barrier.
   - **Depth $\ge 2$ mixed SPN maps (R10, R11) $\to$ exponential denominator blowup and
     key-recovery hardness.** Inserting a generic $\mathbb{F}_2$-affine layer $A_2$ between two
     inversions mixes Frobenius powers $u^{-2^j}$ of $u = A_1(x)$; clearing by their least common
     denominator $u^{2^J}$ already produces degree $2^J$ (up to $2^{n-1}$) in $u$—where $u$ itself
     is a linearized polynomial of degree up to $2^{n-1}$ in $x$—breaking every low-degree
     algebraic reduction (R10 `generic`: 0/110 exact for `poly`, `fixed`, `lattice`, and `es`;
     R11: local search already fails on one-layer inversion at $n \ge 8$). Recovering a
     depth-$\ge 2$ mixed SPN from input–output pairs is key recovery on a reduced-round AES-like
     cipher—the precise boundary where finite learning stops being linear algebra / decoding and
     meets symmetric-cryptanalysis hardness (an expectation connecting the measured wall to
     cryptanalysis, not a complexity-theoretic proof here).
