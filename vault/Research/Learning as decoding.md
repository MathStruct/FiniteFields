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

## What is new and what is not

Everything above except the lattice ordering is textbook coding theory or learning theory,
restated for this repository. Open, and worth an R-item each:

1. **The large-field conjecture.** At $n = 8, 16$, compare sample counts and running times for
   learning $\mathbb{F}_{2^n}$-affine and low-degree targets with (a) the algebraic learner over
   $\mathbb{F}_{2^n}$, (b) the same learner over $\mathbb{F}_2$ on the bit encoding, (c) reverse
   derivative ascent, (d) a small neural network. Expectation: (a) needs about $N$ samples, the
   others far more.
2. **The lattice prior.** Does SRM over the divisor lattice beat a fixed class when the target
   is defined over an unknown subfield, and is the gain the $d/n$ of the counting bound?
3. **Beyond polynomial classes.** Networks of $\mathbb{F}_2$-affine layers and inversion express
   functions of very high degree (inversion has degree $2^n - 2$). Is there a parametrized
   class with that expressivity whose learning still reduces to decoding? If not, that is the
   precise point where a finite learning theory stops being linear algebra.
