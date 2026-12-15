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
> Checks: `research/finite_learning/checks.py` (items 6, 7).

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
3. **Beyond polynomial classes.** Networks of $\mathbb{F}_2$-affine layers and inversion express
   functions of very high degree (inversion has degree $2^n - 2$). Is there a parametrized
   class with that expressivity whose learning still reduces to decoding? If not, that is the
   precise point where a finite learning theory stops being linear algebra.
