#open-problem #characteristic-2

> **Research note (2026-12-15; updated after R7–R11, 2026-12-23), asked by the maintainer.** Can a network
> $f(x) = \sigma(Ax + b)$ over the canonical fields $\mathbb{F}_{2^n} \subset \mathbf{On}_2$ be
> *trained* without gradients, by a rule that prefers smaller subfields? The first revision fixed
> three errors ($\sigma$ is plain inversion; "reach a subfield" is solved by constant networks;
> Frobenius span rank is not subfield degree). The R7–R11 round settles the search-signal question:
> $\mathbb{F}_{2^n}$ admits no nontrivial multiplicatively compatible metric, basis-dependent
> syndrome weights lose their slope under generic layers (R7) and fail to help local search (R11),
> and lower-degree activations (transverse gates, norm readouts; R8) smooth the landscape without
> overcoming local search at $n \ge 8$ (R11). What survives is the subfield lattice as an
> **ordering of algebraic hypothesis classes** (an Occam prior), developed in
> [[Learning as decoding]].

> mathlib: [`FiniteField.pow_card_sub_one_eq_one`](https://leanprover-community.github.io/mathlib4_docs/Mathlib/FieldTheory/Finite/Basic.html#FiniteField.pow_card_sub_one_eq_one),
> [`Algebra.trace_algebraMap`](https://leanprover-community.github.io/mathlib4_docs/Mathlib/RingTheory/Trace/Defs.html#Algebra.trace_algebraMap).
> Sources: G. S. H. Cruttwell, B. Gavranović, N. Ghani, P. Wilson, F. Zanasi, *Categorical
> Foundations of Gradient-Based Learning*
> ([arXiv:2103.01931](https://arxiv.org/abs/2103.01931)): the gradient-based paradigm,
> Example 3.2 and 4.4 for Boolean circuits. P. Wilson, F. Zanasi, *Reverse Derivative Ascent: A
> Categorical Approach to Learning Boolean Circuits*, EPTCS 333 (2021) 247–260
> ([arXiv:2101.10488](https://arxiv.org/abs/2101.10488)): learning without descent over
> $\mathbb{Z}_2$, no field or subfield structure. (The first draft attributed both papers to wrong
> authors; corrected from the arXiv records.)
> Julia: `src/nimfield.jl` (`minimal_degree`, `reduce_field`, `embed`); `src/frobenius.jl`
> (`frobenius_syndrome`, `syndrome_weight`, `level_distance`); `src/splitting.jl`
> (`SubfieldSplitting`, `transverse_gate`); `src/traceform.jl` (`field_norm`); `src/anf.jl`
> (`algebraic_degree`).
> Checks: `research/finite_learning/checks.py` (items 1, 1b, 2); R7: `research/finite_learning/test_r6.jl`,
> `GradedDistance.jl`, `r7_experiment.jl`; R8: `test_r6.jl`, `ControlledDegree.jl`,
> `r8_experiment.jl`; R10: `R10.jl`, `r6_experiment.jl`; R11: `test_r6.jl`, `EvolutionSearch.jl`,
> `r11_experiment.jl`.

## The model

A layer is $\mathbb{F}_2$-affine ($A$ an $n \times n$ bit-matrix acting on the rank encoding, $b$
a bit-vector) followed by $\sigma = \operatorname{inv} \circ \operatorname{reduce}$, where
$\operatorname{reduce}$ moves $x$ into the smallest subfield containing it and $\sigma(0) = 0$.

1. **$\sigma$ is field inversion, for every $x$.** The inverse of $x$ in a subfield $E \ni x$ is
   the inverse in $\mathbb{F}_{2^n}$ (inverses are unique and $E$ is closed under them), so
   $\sigma(x) = x^{-1} = x^{2^n - 2}$. `reduce` changes the *storage type*, never the value; it
   matters for speed, not for the mathematics. (Checks, item 2.)
2. Hence a layer is "inversion after an $\mathbb{F}_2$-affine map": the shape of one round of
   a substitution–permutation network (the AES S-box is inversion in $\mathbb{F}_{2^8}$ followed
   by an $\mathbb{F}_2$-affine map). That inversion commutes with every inclusion
   $\mathbb{F}_{2^d} \subset \mathbb{F}_{2^n}$ is automatic and carries no extra information.
3. Both ingredients are choice-free in the rank encoding: no polynomial or table choices. This,
   not the nonlinearity, is what is specific to this repository.

## What is a learning task here

The first draft's goal, "the outputs reduce into a target subfield $E$", is met by $A = 0$,
$b \in E$: a constant network. A learning task needs **data**: samples $(x_i, y_i)$ from an
unknown target, a hypothesis class (the maps the network can express) and a loss, e.g. the
number of mismatches $\#\{i : f(x_i) \ne y_i\}$ or the Hamming distance of the bit encodings.
Subfields can then enter in two ways:

- as a **constraint on the hypothesis** (prefer networks whose parameters, or whose function, is
  defined over a small subfield), which is an Occam ordering, see [[Learning as decoding]]; or
- as a **search signal** (prefer parameters whose intermediate values lie near subfields). The
  rest of this note shows why the second is weak.

## The needle-in-plateau obstruction

The fitness "minimal subfield degree of the intermediate/output values" (`minimal_degree`) is a
step function. For prime $n$ it is binary: in $\mathbb{F}_{2^{107}}$ every element has degree $1$
or $107$. A proper subfield $\mathbb{F}_{2^d}$ holds $2^d$ of the $2^n$ elements, so a random
perturbation lands an intermediate value in it with probability about $2^{d-n}$. Parallel
random search on this fitness samples needles on a flat plateau.

## The candidate graded measures, and why they do not grade

1. **Frobenius span rank** $\dim_{\mathbb{F}_2}\operatorname{span}\{1, x, x^2, x^4, \dots\}$.
   The span of the conjugates of $x$ is the cyclic $\mathbb{F}_2[t]$-module generated by $x$, $t$
   acting as Frobenius; its dimension is the degree of the $t$-annihilator of $x$, a divisor of
   $t^d - 1$ for $d = [\mathbb{F}_2(x):\mathbb{F}_2]$. The span rank is that dimension, plus one if
   $1$ is not already in the span: **at most $d + 1$, possibly less than $d$, and equal to $d$
   only when $x$ is (nearly) a normal element of $\mathbb{F}_{2^d}$**; it is *not* the degree. In $\mathbb{F}_{2^6}$
   the 54 elements of degree 6 have span rank 4 (6 elements), 5 (24) or 6 (24) (checks, item 1).
   It measures position in the Frobenius module, not distance to a subfield: a degree-6 element
   of span rank 4 is no "closer" to $\mathbb{F}_8$ than one of rank 6. At $n = 107$,
   $\operatorname{ord}_{107}(2) = 106$, so $t^{107} - 1 = (t - 1)\,\Phi_{107}$ with $\Phi_{107}$
   irreducible, and every degree-107 element has span rank 106 or 107 (item 1b): binary again.
2. **Multiplicative cosets.** For $d \mid n$ the unit group of $\mathbb{F}_{2^d}$ is the unique
   subgroup of order $2^d - 1$ of the cyclic group $\mathbb{F}_{2^n}^\times$. The coset of $x$ is
   a canonical label, but the cosets form a cyclic group with no order compatible with the
   field operations, so "nearer coset" has no meaning; and $x \in \mathbb{F}_{2^d}^\times$ iff
   $x^{2^d - 1} = 1$, again a single needle. (Expectation, not tested.)
3. **Norm and trace.** $\operatorname{Tr}_{F/E}$ and $N_{F/E}$ are canonical $E$-valued
   projections defined on all of $F$. They are useful as *output maps* (a network that must
   answer in $E$ can end with a trace), not as distances.

**The sharper obstruction (replacing the earlier Galois-orbit conjecture).** An earlier version of
this note conjectured that no single-element field invariant can grade because Frobenius
automorphisms preserve every such invariant and act transitively on the roots of a minimal
polynomial. That argument is too weak on its own: Frobenius powers $\sigma^k(x) = x^{2^k}$ act
transitively only *within* one minimal polynomial (orbits of size
$d = [\mathbb{F}_2(x) : \mathbb{F}_2] \le n$), so partitioning the $2^n$ elements of
$\mathbb{F}_{2^n}$ by minimal degree gives $\sum_{d \mid n} d\,I(d) = 2^n$, where $I(d)$ is the
number of orbits of degree $d$. Every orbit has size at most $n$, so $\mathbb{F}_{2^n}$ has at
least $2^n/n$ orbits in total, and Möbius inversion gives
$I(n) = \frac{1}{n}\sum_{d \mid n} \mu(n/d)\,2^d \sim 2^n/n$ orbits of degree $n$ alone. Except
at $n = 2$ (where $I(2) = (2^2 - 2)/2 = 1$, so both degree-2 elements of $\mathbb{F}_4$ lie in
one orbit), there are multiple degree-$n$ orbits ($I(1) = 2$, $I(3) = 2$, $I(4) = 3$, and for
$n \ge 5$, $n\,I(n) \ge 2^n - \sum_{d \le n/2} 2^d > 2^n - 2^{n/2 + 1} > n$, hence $I(n) \ge 2$).
Thus for $n \ne 2$, automorphism invariance does not force all degree-$n$ elements to share one
value.

The actual obstruction is multiplicative, not Galois-theoretic:

**Theorem (no nontrivial field-compatible metric on $\mathbb{F}_{2^n}$).** Let
$|\cdot| : \mathbb{F}_{2^n} \to \mathbb{R}_{\ge 0}$ satisfy $|x| = 0 \iff x = 0$ and
$|xy| = |x|\,|y|$ (in particular, any absolute value on $\mathbb{F}_{2^n}$). Then $|x| = 1$ for
every $x \in \mathbb{F}_{2^n}^\times$, so the induced metric $d(x, y) = |x - y|$ is the discrete
metric ($0$ if $x = y$, $1$ otherwise).

*Proof.* Every $x \in \mathbb{F}_{2^n}^\times$ satisfies $x^{2^n - 1} = 1$ (mathlib:
[`FiniteField.pow_card_sub_one_eq_one`](https://leanprover-community.github.io/mathlib4_docs/Mathlib/FieldTheory/Finite/Basic.html#FiniteField.pow_card_sub_one_eq_one)).
By multiplicativity, $|x|^{2^n - 1} = |x^{2^n - 1}| = |1| = 1$ (since $|1|^2 = |1|$ and
$|1| > 0$). Because $|x| \in \mathbb{R}_{> 0}$ and $2^n - 1 \ge 1$, the unique positive real root
is $|x| = 1$. $\square$

The same torsion argument rules out any nontrivial valuation $v : \mathbb{F}_{2^n}^\times \to G$
into a torsion-free ordered group ($(2^n - 1)\,v(x) = v(1) = 0 \implies v(x) = 0$), and
$1 + 1 = 0$ rules out any field ordering compatible with addition. Consequently, any non-constant
distance or graded measure on $\mathbb{F}_{2^n}$ **must abandon multiplicative compatibility**—it
either relies on a coarse canonical filtration (such as the subfield lattice itself, which is a
step function) or depends on a choice of additive $\mathbb{F}_2$-basis (an encoding, such as the
syndrome weight $w_d$ or level distance $\ell_j$ tested in R7 below). For basis-dependent
measures like $w_d$, R7 finds that grading depends on the encoding and loses its neighbour slope
under multiplication by $a \in F^\times$ as well as under generic $\mathbb{F}_2$-affine layers.

## Results of R7 (2026-12-17): the syndrome weight as a graded distance

> Code: `research/finite_learning/GradedDistance.jl`, checks `test_r6.jl` (the round's test
> file; R7 part), driver `r7_experiment.jl` (exhaustive, 12 s); results
> `results/r7_summary.md` and `results/r7_correlations.csv`. Library: `frobenius_syndrome`,
> `syndrome_weight`, `level_distance` (J13, `src/frobenius.md`). Fields: the rank-encoded
> `nim_field(6)`, `GF256`, `nim_field(12)` of $\mathbf{On}_2$, and `conway_field(6, 8, 12)` as
> contrast; every $d \mid n$.

The candidates above are invariants of a single element and are binary. The Frobenius syndrome
$\varphi_d(x) = x^{2^d} + x$ gives a different kind of measure: $w_d(x) = w_H(\varphi_d(x))$, the
Hamming weight of its stored bits, is an integer, $0$ exactly on $E = \mathbb{F}_{2^d}$, and
constant on the cosets $x + E$. It depends on the basis, so it is **not** a field invariant and the
conjecture above does not apply to it. R7 measures whether it grades and whether the grading
survives a layer.

**1. Kernel and range** (`test_r6.jl`, table 1 of the summary). $\ker\varphi_d$ equals
$\mathbb{F}_{2^d}$ (membership by the least $e$ with $x^{2^e} = x$, computed with `*`) for all six
fields and every $d \mid n$. In the rank encoding the image $W = \varphi_d(F)$ (dimension $n - d$)
is a **coordinate subspace** for $d = 1, 2, 4, 6$. So $w_d$ takes exactly the values
$0, 1, \dots, n - d$, with no gaps. The exception is the cubic subfield, $d = 3$ for $n = 6$ and
$n = 12$: two coordinates of $W$ coincide, the support has $n - d + 2$ coordinates and $w_d$ runs
to $n - d + 1$. The range $[0, n - d]$ asked for in the task list therefore holds in the rank
encoding except at $d = 3$. In the Conway fields it fails more widely: the range reaches 6 for
$n = 8$, $d = 4$ and 12 for $n = 12$, $d = 1, 2$, and it has gaps ($\{0, 2, 4\}$ for $n = 6$,
$d = 2$). The step under a single-bit flip is at most $\max_i w_d(e_i)$ (linearity and
subadditivity; tested for every $x$ and $i$). In the rank encoding it is 1–5, and only 1 for
$\mathbb{F}_{16} \subset \mathbb{F}_{256}$ and $\mathbb{F}_{64} \subset \mathbb{F}_{2^{12}}$. In
the Conway fields it is 4–9.

**2. The nimber chain.** On $\mathbb{F}_{256}$ the high-bit length $\ell_j$ is $0$ exactly on
level $j$, takes every value $0, \dots, 8 - 2^j$, and its zero levels are nested with the first
zero at `minimal_level` (exhaustive): it separates
$\mathbb{F}_2 \subset \mathbb{F}_4 \subset \mathbb{F}_{16} \subset \mathbb{F}_{256}$.

**3. Exact neighbour correlation for $\mathbb{F}_2$-affine layers.** Let $g = w_d \circ T$ with
$T(x) = Lx + b$ bijective. Let $\rho$ be the Pearson correlation of $(g(x), g(x \oplus e_i))$
over all $x$ and $i$. Then

$$
\rho = \frac{1}{n}\sum_{i} \frac{\sum_C c_C^2\,(-1)^{v_i[C]}}{\sum_C c_C^2}, \qquad v_i = \varphi_d(L e_i),
$$

where $C$ runs over the classes of support coordinates that agree on $W$, $c_C = |C|$, and
$v_i[C]$ is the common bit of $v_i$ on $C$. *Proof.* $u = \varphi_d(Tx)$ is uniform on $W$, and
$g(x \oplus e_i) = w_H(u + v_i)$. A coordinate bit $u_j$ is a linear functional on $W$. Two such
bits are independent unless they are the same functional, and then they agree. So
$\operatorname{Var} w_H(u) = \tfrac14 \sum_C c_C^2$ and
$\operatorname{Cov}(w_H(u), w_H(u + v)) = \tfrac14\sum_C c_C^2 (-1)^{v[C]}$. Both terms of every
pair have the same distribution, so the pooled correlation is the mean over $i$. When $W$ is a
coordinate subspace of dimension $m$, this reads $\rho = 1 - 2\,\overline{w_H(v_i)}/m$. For $L$
uniform among invertible maps, $L e_i$ is uniform on $F \setminus \{0\}$ and every class
functional is nonzero on $F$, so **$\mathbb{E}\rho = -1/(2^n - 1)$**. The tests check the formula
against the measured $\rho$ to $10^{-10}$, and the mean exactly.

**4. Measured** (table 2; 20 random maps per row; at $n = 12$ a random permutation gives
$|\rho| \le 0.02$):

| $g = w_d \circ T$, $T$ = | rank encoding, $\rho$ | Conway, $\rho$ |
|---|---|---|
| identity | 0.29 – 0.83 (0.75 and 0.83 at $d = n/2$) | −0.10 – 0.36 |
| $ax + b$, $a \in E^\times$ | 0.04 – 0.69 (mean over maps) | 0.03 – 0.36 |
| $ax + b$, $a \in F^\times$ | −0.10 – 0.09 | −0.05 – 0.09 |
| random $\mathbb{F}_2$-affine $Lx + b$ | −0.04 – 0.04 (sd 0.07–0.23) | −0.07 – 0.09 |
| inversion $x^{-1}$ | −0.03 – 0.14 | −0.003 – 0.06 |
| inversion after random $\mathbb{F}_2$-affine | −0.03 – 0.01 (sd 0.004–0.09) | −0.02 – 0.005 |
| random permutation | −0.04 – 0.002 | −0.04 – 0.00 |

On $\mathbb{F}_{256}$, $\ell_j$ has $\rho = 0.65$–$0.68$ and $\ell_j \circ \mathrm{inv}$ has
$0.18$–$0.23$. Inversion preserves the levels, so $\ell_j(x^{-1}) = 0 \iff \ell_j(x) = 0$, and
part of the correlation survives.

**Verdict on R7.** The task list's claim was that the additive slope survives $Ax + b$ and is
destroyed by inversion. That is **false as stated**. The slope is the slope of the encoding:
it is strongest in the rank encoding at large $d$, and it survives a layer exactly when the
syndromes $\varphi_d(L e_i)$ of the layer's columns have low weight. That holds for the identity
and in part for multiplication by $E^\times$. A *generic* $\mathbb{F}_2$-affine layer already
destroys it, in expectation exactly ($\mathbb{E}\rho = -1/(2^n - 1)$). Field multiplication by
$a \in F^\times$ destroys it too. Inversion on its own keeps a small residue (up to 0.14; presumably because it preserves
$E$ and commutes with the Frobenius, not shown). Inversion after a random affine layer cannot be
told apart from a random permutation (at $n = 12$ its sd is 0.004–0.007, against 0.006–0.008 for
the permutation). For R11 this means: a syndrome-regularised fitness can only help on
pre-activations $Ax + b$ whose layer is near-structured. It carries no signal through a generic
layer. Not measured: $n > 12$, `DynNim`, and other bases (normal bases, the nimber complements of
J14).

## Results of R8 (2026-12-17): the transverse gate and the norm readout

> Code: `research/finite_learning/ControlledDegree.jl`, checks `test_r6.jl` (R8 part), driver
> `r8_experiment.jl` (exhaustive, 8 s); results `results/r8_summary.md` and
> `results/r8_degrees.csv`. Library: `SubfieldSplitting`, `transverse_gate` (J14,
> `src/splitting.md`), `field_norm` (J12), `algebraic_degree` (J15). Fields: `nim_field(6)`
> ($d = 2$, trace-kernel complement; $d = 3$, coordinate complement), `GF256` (nimber upper bits,
> $d = 1, 2, 4$), `nim_field(12)` ($d = 4, 6$), and `conway_field(6, 8, 12)` as contrast.

R7 found no slope that survives a generic layer. R8 looks at the other half of the design: an
activation whose **algebraic degree over $\mathbb{F}_2$ is controlled**, unlike inversion (degree
$n - 1$ in one step), and an $E$-valued readout of known degree. Write
$x = x_E + x_\perp$ for the splitting $F = E \oplus E^\perp$, $c \in \mathbb{F}_2^m$ ($m = n - d$)
for the coordinates of $x_\perp$, and $\sigma_{\text{trans}}(x) = x_E + \tilde\sigma(x_\perp)$ with
the J14 default $\tilde\sigma(c)_i = c_i c_{i+1}$ (`c & (c >> 1)`).

**1. Fixes $E$, contracts the transverse weight** (tests, every $x$ of every configuration).
$\sigma_{\text{trans}}$ keeps $x_E$ and fixes $E$ pointwise. One step removes the top bit of every
run of ones in $c$, so the transverse weight drops by exactly the number of runs, $w' = w -
\#\text{runs}(c) \le w - 1$ off $E$. The number of steps to reach $E$ is the length of the longest
run of $c$, at most $m$; the weight-1 shell reaches $E$ in one step. Because
$x \mapsto (x_E, c)$ is a bijection, all of this depends only on $m$, not on the field, the
encoding or the kind of complement: the contraction tables of the summary are identical for
`nim_field(6)`, $d = 2$ (trace kernel) and `conway_field(8)`, $d = 4$ (both $m = 4$). Their means
follow $\mathbb{E}[w' \mid w] = w(w - 1)/m$ (each of the $m - 1$ adjacent pairs is fully set with
probability $\binom{m-2}{w-2}/\binom{m}{w}$ when $c$ is uniform of weight $w$; matches every row of
table 2). The gate is not injective: its image has $2^d \cdot |\{c \,\&\, (c \gg 1)\}|$ elements
(28 of 64 at $n = 6$, $d = 2$; 112 of 256 at $n = 8$, $d = 4$).

*Against the syndrome weight of R7* (basis-independent kernel, basis-dependent weight): one step
never increases $w_d$ for the nimber coordinate complements at $d = n/2$ ($\mathbb{F}_{16} \subset
\mathbb{F}_{256}$, $\mathbb{F}_{64} \subset \mathbb{F}_{2^{12}}$, strictly decreasing for every
$x \notin E$) and for $\mathbb{F}_8 \subset$ `nim_field(6)`; elsewhere in the rank encoding it
does not increase for 89–93 % of $x \notin E$. In the Conway fields only 57–93 %. Inversion, for
contrast, lowers the transverse weight for only 29–41 % of $x \notin E$ (its mean change is
exactly 0, since it permutes $F \setminus E$).

**2. Controlled degree** (tests and table 3). $\sigma_{\text{trans}}^t$ keeps $x_E$ and sends
$c_i \mapsto c_i c_{i+1} \cdots c_{i+t}$, so its algebraic degree is exactly $t + 1$ while
$t + 1 \le m$, and 1 afterwards (the projection onto $E$). Measured in all ten configurations. A
network of $t$ gates with random full-rank $\mathbb{F}_2$-affine layers between them has degree at
most $2^t$; on $\mathbb{F}_{256}$, $d = 4$ the measured degrees are 2; 3–4; 4–6; 6–8 for
$t = 1, \dots, 4$ (20 networks each), against 7 (the maximum for a permutation) for inversion at
every depth.

**3. The norm readout** $f(x) = N_{F/E}(Ax + b)$, $E = \mathbb{F}_{16}$ (tests, table 4).
$N_{F/E}(x) = \prod_{i < k} x^{2^{di}}$ is a product of $k = n/d$ $\mathbb{F}_2$-linear maps, so
its degree is at most $k$; measured **exactly $n/d$ for every $d \mid n$** in all six fields of R7
(the exponent $(2^n - 1)/(2^d - 1)$ has binary weight $k$, consistent with
$\deg x^e = \mathrm{wt}(e)$, J15). The algebraic degree is invariant under an affine bijection of
the input, so the backlog's claim "$= k$ for generic full-rank $Ax + b$" holds for **every**
full-rank $A$, and for $a x + b$, $a \in F^\times$: measured $k$ in all 20 + 20 samples for
`GF256`, `nim_field(12)`, `conway_field(8)`, `conway_field(12)`. For rank $r < n$ the map factors
through $r$ coordinates, so the degree is at most $\min(k, r)$ (tested); it equals $\min(k, r)$ in
most samples, less in 0–4 of 20 at each $r \le k$. As a readout, $N_{F/E}$ is onto $E$ with every
nonzero fibre of size $(2^n - 1)/(2^d - 1)$ (tested) and zero only at 0. With a gate network
before it, the degree on $\mathbb{F}_{256}$ is 3–4, 5–6, 6–8, 7–8 for $t = 1, \dots, 4$.

**Verdict on R8.** Both claims of the backlog hold, the second in a stronger form: the gate fixes
$E$ pointwise and contracts the transverse weight by at least one per step, and the norm readout
has degree $\le k$ always and $= k$ for every (not just generic) full-rank layer. Both are
consequences of the definitions (proofs above), so the measurements confirm the constructions
rather than discover anything about learning. What R8 adds for the learners: with the gate, the
degree of a depth-$t$ network is controlled ($\le 2^t$, measured lower), while one inversion
already reaches degree $n - 1$; so every output bit of a depth-$t$ gate network lies in the
Reed–Muller code of order $2^t$, the kind of class [[Learning as decoding]] can decode, at the
price of the gate being far from injective. (R11 tests this for local search below—lifting
successes at $n \le 6$ from 20/96 to 32/96 on mismatch and from 9/96 to 34/96 on Hamming while
still giving 0/40 at $n \ge 8$—and R10 in [[Learning as decoding]] measures rational decoding
against local search.) The
contraction is a property of the coordinates $c$ alone, so like R7's slope it is only visible to a
learner through the splitting, i.e. after a layer that respects it. Not measured: other $g$ than
`c & (c >> 1)`; $n > 12$; `DynNim`; whether the gate networks can express the targets of R10.

## Results of R11 (2026-12-17): the $(1 + \lambda)$ evolution strategy

> Code: `research/finite_learning/EvolutionSearch.jl`, checks `test_r6.jl` (R11 part), driver
> `r11_experiment.jl` (164 s); results `results/r11_summary.md` and `results/r11_rates.csv`.
> Library: `syndrome_weight` (J13), `SubfieldSplitting`/`transverse_gate` (J14), `minimal_degree`.
> Fields: `nim_field(4)` (= `GF16`), `nim_field(6)` ($d = 2, 3$), `GF256` ($d = 4$),
> `nim_field(12)` ($d = 6$).

R11 is the control for R10: a learner with **no algebraic solver**. The hypothesis is one layer
$f(x) = \mathrm{act}(Ax + b)$ with $A$ an $\mathbb{F}_2$-bit-matrix and $b$ a bit-vector, so
$n(n+1)$ parameter bits; the target is drawn from the same class, either with a generic full-rank
layer or with a **structured** one ($x \mapsto ax + b$, $a \in E^\times$, $b \in E$, the kind whose
slope R7 found to survive). The activation is either inversion (the note's $\sigma$) or the
transverse gate of R8. The search is a $(1 + \lambda)$ ES, $\lambda = 16$, per-bit mutation rate
$1/(n(n+1))$ (one expected flip), neutral acceptance (an offspring of equal fitness replaces the
parent: drift along the plateaus; measured better than strict acceptance), $m = 24$ samples, at most
$2 \cdot 10^5$ fitness evaluations per run. Success is zero mismatches on the samples; the found
layer is then checked against the target on **all** of $F$. Fitnesses: mismatch loss
$\#\{i: f(x_i) \ne y_i\}$, Hamming loss $\sum_i w_H(f(x_i) \oplus y_i)$, the syndrome-regularised
Hamming loss $L_{\text{data}} + \alpha \sum_i w_H(\varphi_d(Ax_i + b))$ ($\alpha = 0.1, 1.0$), and
the data-free `minimal_degree` fitness $\sum_i \deg(f(x_i))$ of the obstruction. Uniform random
search on the same budget is the control.

**1. The degree fitness fails, as predicted: 0 of 272 runs.** In every field, with either
activation, the search on $\sum_i \mathrm{minimal\_degree}(f(x_i))$ never fitted the data (final
error 0.85–1.00). This is not budget: the fitness has a global minimum that is **wrong by
construction**, attained by the constant network $A = 0$, $b = 1$ (every output $1 \in
\mathbb{F}_2$, loss $m$; tested exhaustively, and no layer scores below $m$). It is the
needle-in-plateau obstruction made concrete, and it confirms the note's item 4.

**2. The syndrome regulariser does not help, and enough of it hurts.** Totals over all
configurations (136 runs each per activation): Hamming alone 9 (inversion) and 34 (gate);
$\alpha = 0.1$: 11 and 31; $\alpha = 1.0$: 9 and **1**. At $\alpha = 1$ the penalty outweighs the
data term and the search is pulled to layers whose pre-activations sit near $E$, which the targets
are not. Nor does it help where R7 said the slope survives: with structured targets,
$\alpha = 0.1$ gives 5/68 (inversion) and 17/68 (gate) against 4/68 and 17/68 unregularised. R7's
verdict carries over to parameter space: the regulariser rewards near-structured *layers*, which is
not the same as being near the target layer, so it adds no usable signal.

**3. The activation decides the landscape, not the fitness.** Mean Hamming loss (over all of $F$)
of a parent after $k$ bit flips with replacement (repeats can cancel), against the loss of an independent random layer:

| field | activation | $k = 1$ | 2 | 3 | 6 | random | total |
|---|---|---|---|---|---|---|---|
| `GF16` | inversion | 21 | 21 | 27 | 29 | 32 | 64 |
| `GF16` | gate | 7 | 13 | 15 | 19 | 22 | 64 |
| `nim_field(6)` | inversion | 100 | 141 | 155 | 184 | 192 | 384 |
| `nim_field(6)` | gate | 50 | 71 | 105 | 140 | 185 | 384 |
| `GF256` | inversion | 575 | 718 | 835 | 980 | 1024 | 2048 |
| `GF256` | gate | 125 | 215 | 298 | 482 | 800 | 2048 |
| `nim_field(12)` | inversion | 13180 | 17788 | 20498 | 23338 | 24582 | 49152 |
| `nim_field(12)` | gate | 2125 | 3968 | 5530 | 8781 | 19955 | 49152 |

A single wrong parameter bit already costs inversion 54 % of the random-layer loss at $n = 12$
(2/3 of it at $n = 6$), against 11 % for the gate: inversion flattens the loss to the random level
within a few bits, the gate keeps a slope out to $k = 6$. Accordingly the ES solved 32–34 of 136
gate runs and 9–20 of 136 inversion runs, with the same fitnesses. This is the R8 degree bound
seen from the search side: the gate has algebraic degree $t + 1$, inversion $n - 1$, and a
low-degree map changes little when one input bit of its pre-activation changes.

**4. The step loss beat the graded loss for inversion** (20/136 against 9/136; for the gate they
tie, 32 against 34). Unexpected, and the counts are small, but it points the same way as 3: once
inversion has destroyed the bit correlation, grading the loss by wrong bits adds noise rather than
slope, while the mismatch count at least tracks exact agreements.

**5. Nothing was solved at $n \ge 8$.** Every run on `GF256` and `nim_field(12)` failed, for every
fitness, with final errors 0.56–1.00; all 191 successes (of 1632 runs; 189 of them reproduce the
target on all of $F$) are at $n = 4$ and $n = 6$. At $n = 4$, random search solved 32/32 gate
and 12/32 inversion trials. Mismatch ES solved 30/32 and 18/32 respectively. The denominator
96 would pool both field sizes.

**Verdict on R11.** A gradient-free local search over the layer's parameter bits is not a learner
for this class beyond toy sizes, and neither subfield-derived fitness rescues it: the
`minimal_degree` fitness is minimised by a constant network, and the R7 syndrome weight carries no
signal into parameter space. What does matter is the algebraic degree of the activation (R8): the
gate is three times as learnable as inversion by every measure here. The comparison R10 needs is
therefore lopsided before it starts — R9's `rational_solve` recovers a one-layer rational target
from $\lceil d(r_1 + r_2 + 1)/n \rceil$ samples in microseconds, where the ES at $n = 8$ fails with
$2 \cdot 10^5$ evaluations. **Not measured:** other mutation operators (block flips, column
swaps), restarts, population-based or crossover variants, $(1 + \lambda)$ with adaptive rate,
reverse derivative ascent on this parametrisation (the note's item 2 still lists it), depth
$\ge 2$, and $\alpha$ between 0.1 and 1.

## Alternatives to inversion and their measured outcomes (R12)

Plain field inversion $\sigma(x) = x^{-1}$ ($\sigma(0) = 0$) is bijective and commutes with every
subfield inclusion, but reaches maximum Boolean algebraic degree $n - 1$ in a single layer (R8),
scrambles bit correlation (R7), and flattens the local-search landscape (a single wrong parameter
bit already costs 54 % of the random-layer loss at $n = 12$; R11 solves 9–20/96 runs at
$n \le 6$—9–20/136 overall—and 0/40 at $n \ge 8$). At depth 1 it is still algebraically decodable
by clearing denominators (R9/R10), whereas at depth $\ge 2$ with generic $\mathbb{F}_2$-affine
layers every learner tested in R10 scores 0/110 ([[Learning as decoding]], "Results of R10").

Three alternatives to plain inversion were considered in this round:

| activation / readout | preserves $E$? | algebraic degree (depth 1) | measured outcome (R8, R11) | main limitation |
|---|---|---|---|---|
| **Plain inversion** $x^{-1}$ | yes (as set; commutes with inclusions) | $n - 1$ | R11: 9–20/96 at $n \le 6$ (0/40 at $n \ge 8$); R10: 110/110 at depth 1 (rational SRM), 0/110 generic depth 2 | degree cliff in 1 layer; depth-2 generic wall |
| **Piecewise subfield-identity** ($x$ on $E$, $x^{-1}$ off $E$) | fixes $E$ pointwise | not measured (agrees with $x^{-1}$, of full-field degree $n - 1$, on a $1 - 2^{d-n}$ fraction of inputs) | exact count: $|E|/|F| = 2^{d-n} \le 2^{-n/2}$ | $2^{-n/2}$ sparsity: almost all inputs miss $E$ |
| **Transverse gate** $\sigma_{\text{trans}}(x) = x_E + \tilde\sigma(x_\perp)$ | fixes $E$ pointwise | 2 ($\deg \sigma_{\text{trans}}^t = t + 1$ for $1 \le t < m$, then $1$ at $t = m$) | R8: contracts $w$ by $\ge 1$ every step; R11: 32–34/96 at $n \le 6$ (11 % 1-bit loss at $n = 12$), 0/40 at $n \ge 8$ | non-injective; odd vs. even $n/d$ splitting split; still fails local search at $n \ge 8$ |
| **Linear extension + norm readout** $N_{F/E}(Ax + b)$, $F = \mathbb{F}_{2^{kd}}$ | surjective onto $E$ | exactly $k = n/d$ for every full-rank $A$ | R8: exact degree $k$ on all 6 fields and all full-rank layers; $\le \min(k, r)$ at rank $r$ | expressivity capped at $\mathrm{RM}(k, \cdot)$; learning not separately run in R10/R11 |

1. **Piecewise subfield-identity.** Defining $\sigma(x) = x$ for $x \in E$ and $\sigma(x) = x^{-1}$
   for $x \notin E$ fixes $E$ pointwise, so pre-activations inside $E$ pass linearly. Because
   $|E|/|F| = 2^{d - n}$, even at the largest proper subfield $d = n/2$ the linear region has
   density only $2^{-n/2}$ ($1/16$ in $\mathbb{F}_{256}$, $1/64$ in $\mathbb{F}_{2^{12}}$,
   $2^{-64}$ in $\mathbb{F}_{2^{128}}$). On the remaining $1 - 2^{d-n}$ fraction of inputs, the
   map is still inversion. This is an exact counting obstruction rather than an empirical one
   (the piecewise map was not separately benchmarked in R8 or R11).
2. **Transverse gates and the odd vs. even $n/d$ split (J14, R8, R11).** Splitting
   $F = E \oplus E^\perp$ and acting nonlinearly only on $x_\perp$ fixes $E$ pointwise while
   contracting every $x \notin E$ toward $E$, avoiding the $2^{-n/2}$ sparsity of a pointwise
   patch. The choice of complement splits sharply by the parity of $k = n/d$ (`src/splitting.md`):
   - **$n/d$ odd:** $\operatorname{Tr}_{F/E}(1) = k \bmod 2 = 1$ (mathlib:
     [`Algebra.trace_algebraMap`](https://leanprover-community.github.io/mathlib4_docs/Mathlib/RingTheory/Trace/Defs.html#Algebra.trace_algebraMap)),
     so $E \cap \ker\operatorname{Tr}_{F/E} = \{0\}$ and $F = E \oplus \ker\operatorname{Tr}_{F/E}$
     (`kind = :trace`) is canonical, $E$-linear, and Galois-invariant, with $x_E = \operatorname{Tr}_{F/E}(x)$.
   - **$n/d$ even:** $\operatorname{Tr}_{F/E}(1) = 0$, so $E \subseteq \ker\operatorname{Tr}_{F/E}$
     and no trace complement exists. J14 falls back to the non-pivot unit vectors of $E$'s reduced
     echelon form (`kind = :coordinate`; the upper bits in the nimber rank encoding), which is
     basis-dependent and not Galois-invariant in general (pinned example
     $\mathbb{F}_8 \subset \text{nim\_field}(6)$ in `src/splitting.md`).
   - **Measured outcomes:** with $\tilde\sigma(c) = c \,\&\, (c \gg 1)$, one step lowers
     transverse weight by $\#\text{runs}(c) \ge 1$ everywhere off $E$
     ($\mathbb{E}[w' \mid w] = w(w - 1)/m$, identical across all ten configurations in R8), and
     depth-$t$ networks on $\mathbb{F}_{256}$ reach degree 2, 3–4, 4–6, 6–8 against 7 for
     inversion. In R11 the smoother landscape improved ES successes at $n \le 6$ by 1.6× on
     mismatch loss (32/96 vs. 20/96) and 3.8× on Hamming loss (34/96 vs. 9/96; 2.3× combined,
     66 vs. 29) and cut the 1-bit flip loss at $n = 12$ from 54 % to 11 %, **yet still gave 0/40
     successes at $n \ge 8$** within the R11 evaluation budgets ($2 \cdot 10^5$ at $n = 8$,
     $10^5$ at $n = 12$). The price is loss of injectivity (image size 28/64 at $n = 6, d = 2$;
     112/256 at $n = 8, d = 4$).
3. **Linear extensions in $\mathbb{F}_{2^{kn}}$ with the norm readout $N_{F/E}$ (J12, R8).**
   Instead of a pointwise nonlinearity inside a base field $E$, map inputs through an
   $\mathbb{F}_2$-affine layer $Ax + b$ in a degree-$k$ extension $F = \mathbb{F}_{2^{kd}}$
   (for $E = \mathbb{F}_{2^d}$, or $\mathbb{F}_{2^{kn}}$ over $\mathbb{F}_{2^n}$) and project back
   to $E$ via the relative norm $f(x) = N_{F/E}(Ax + b)$. In R8, $N_{F/E}$ is onto $E$ with zero
   fibre $\{0\}$ and nonzero fibres of uniform size $(2^{kd} - 1)/(2^d - 1)$; its Boolean
   algebraic degree is **exactly $k$** on all six tested fields and for **every** full-rank
   $\mathbb{F}_2$-affine layer $Ax + b$ (affine invariance of Boolean degree), and
   $\le \min(k, r)$ at rank $r$. Composed after a depth-$t$ gate network on $\mathbb{F}_{256}$
   ($k = 2$), total degree stays controlled (3–4, 5–6, 6–8, 7–8 for $t = 1, \dots, 4$). Every
   output bit of a single extension-plus-norm layer therefore lies in the Reed–Muller class
   $\mathrm{RM}(k, \cdot)$, keeping it algebraically decodable without the degree-$n - 1$ cliff.
   Learning norm-readout targets directly was not run in R10 or R11.

## What remains to test

At $n = 3, 6, 12$ (exhaustive ground truth), with a supervised task, the protocol of the first
draft still applies, re-aimed:

1. Targets: maps $\mathbb{F}_{2^n}^k \to \mathbb{F}_{2^n}$ defined over a subfield $E$ (see
   [[Learning as decoding]] for the definition) versus random maps.
2. Learners: uniform search and a $(1 + \lambda)$ evolution strategy on the mismatch loss (both
   done, R11); reverse derivative ascent on the bit encoding (Wilson–Zanasi); and the algebraic
   learner of [[Learning as decoding]] restricted to $E$.
3. Measure: samples and evaluations needed to reach a consistent hypothesis; whether
   restricting to $E$ lowers the sample count as the counting bound predicts.
4. Baseline for the obstruction: random search with the binary degree fitness (expected to
   fail; confirming it is a deliverable). **Done, R11:** it fails in 272 of 272 runs, and its
   global minimum is a constant network.

## Open questions

- **Beyond basis-dependent search signals:** the theorem above rules out any nontrivial
  field-compatible metric on $\mathbb{F}_{2^n}$, and R7/R11 show that basis-dependent syndrome
  weights fail to guide local search through generic layers. Whether a structured backward-cost
  or probabilistic method over finite circuits can beat coordinate search and algebraic baselines
  is a separate question (see the R15–R22 results in [[What scales in finite-field learning]]).
- **Expressivity:** which maps are compositions of $\mathbb{F}_2$-affine maps and inversion with $k$
  layers of width $w$? (For width 1 and invertible $A$ these maps generate a permutation group of
  $\mathbb{F}_{2^n}$; which one is a literature question about SPN round functions, not checked
  here.) For width 1 and depth 2, R10 in [[Learning as decoding]] finds that none of the 110
  sampled generic targets is recovered by any tested degree-$(2, 2)$ rational or polynomial
  learner (0/110).

## R13 on GF(16)

In the hidden-degree trials, choosing fresh full Frobenius orbits reduced
the mean number of labels to R9's first exact prediction from 2.70 to 2.27
for Möbius targets and from 4.97 to 4.40 for quadratic targets. Maximizing
pairwise disagreement took 2.27 and 4.43 labels respectively. Querying
conjugates within an orbit took 2.47 and 6.33.

A correct prediction can precede identification. For hidden quadratic targets,
fresh orbits left a single hypothesis after 5.57 labels on average, compared
with 5.53 for random queries and 5.23 for disagreement. The advantage for
first prediction therefore does not imply earlier identification.

These are descriptive means over 30 paired draws per family, ten per sampling
degree, with possible repeats. The experiment enumerated every hypothesis
on this small field. See `research/finite_learning/r13_protocol.md`,
`results/r13_summary.md` and `results/r13.csv` in the same research directory.
