#comparison #characteristic-2

> On the small product circuits tested in R15–R22, caching made local search fast.
> Exact enumeration recovered every held-out GF(4) tree, but at about 35 times
> the fit time. No challenger met both the accuracy and time requirements.

> Julia: [R22 protocol and decision rule](https://github.com/MathStruct/FiniteFields/blob/d77c43c/research/finite_learning/r22_protocol.md),
> [experiment](https://github.com/MathStruct/FiniteFields/blob/d77c43c/research/finite_learning/r22_experiment.jl),
> [per-fit data](https://github.com/MathStruct/FiniteFields/blob/d77c43c/research/finite_learning/results/r22.csv),
> [cell summaries](https://github.com/MathStruct/FiniteFields/blob/d77c43c/research/finite_learning/results/r22_cells.csv) and
> [paired intervals](https://github.com/MathStruct/FiniteFields/blob/d77c43c/research/finite_learning/results/r22_intervals.txt).
> Lean: [[Exact pullback of change costs]] gives the identities behind the score tables.

## Two ways to be exact

Suppose a teacher maps four field elements to one label by
$$
y=(ab+u)(cd+v)+w.
$$
A learner sees labelled examples and searches for three biases. It can score
every change to one bias exactly and still miss a better combination.
On the ordinary GF(4) tree with 128 training examples, cached search recovered
the teacher's function in 9 of 20 trials. Scoring all 64 triples under the
R20 noise model recovered it in 20 of 20. Recovery means agreement on all
256 inputs, even when several parameter choices might fit the training set.

Sharing makes scoring itself delicate. When the same bias feeds both
factors, changing it by $h$ adds $h^2$ as well as the two linear terms.
Scoring each occurrence separately misses that term. In the
[R18 pilot](https://github.com/MathStruct/FiniteFields/blob/d77c43c/research/finite_learning/r18_protocol.md)
the independent approximation increased training loss in 22 of 215 coupled
sweeps. Joint accounting fixes that error. It leaves the choice of which
combinations to try open.

## What the held-out trials say

R22 used 20 fresh seeds and 1,520 fits. The GF(4) grid crossed two or four
branches, one or two preprocessing multiplications, tied or separate branch
biases and 16 or 128 examples. Probabilistic fits used only the ordinary
tree. The GF(16) tree used 128 or 2,048 examples and teachers from three
subfield strata. Each comparison pairs the same seeds and cells. Positive
gains mean fewer test errors. Speed above one means faster than cached search.

| Method vs cached search | Test gain in percentage points (95% interval) | Relative speed |
|---|---:|---:|
| Exact change tables | 0 [0, 0] | 0.677× |
| Exact posterior mode | 39.22 [27.27, 50.74] | 0.029× |
| Loopy belief propagation | 37.73 [26.09, 48.79] | 0.00030× |
| Progressive subfields | 1.21 [−2.02, 4.58] | 0.240× |

The table and coordinate searches returned identical models in all 320
grid trials. Doubling width on the shallow untied circuit at 128 examples
raised mean cached fit time from 1.79 to 14.06 microseconds and lowered
recovery from 45% to 25%. Width also changes the number of biases here.
These measurements do not establish an asymptotic scaling law.

Exact enumeration recovered 40 of 40 functions across both sample sizes.
Belief propagation met its numerical stopping criterion in every trial,
yet on seed 2203 with 16 examples it missed 38 of 64 test labels.
Progressive training beat nested random subsets by 13.70 points, but the
interval against direct search included zero. For full-degree GF(16)
teachers, cached search still recovered zero of 20 functions at 2,048
examples. Simply adding examples did little for that search procedure.

Advancement required either a two-point gain within twice the fit time or
a 1.25× speedup within one point of accuracy, using paired interval bounds
against every designated comparator. No candidate qualified. The planned
cellular automaton transfer therefore remains untested.

## R23 · Why cached search missed the GF(16) trees

For this particular tree, expand the product and move the known term left.
$$
y-abcd = (cd)u + (ab)v + t, \qquad t=uv+w.
$$
Each example now gives a linear equation with row $(cd,ab,1)$. Three
independent rows determine $u,v,t$ uniquely. Recover $w=t-uv$ and check
the remaining rows. This gives a direct test of the search explanation
for the GF(16) failures, using the same hypothesis class.

The change of variables is bijective. For consistent data of rank $r$,
the solution space therefore contains exactly $16^{3-r}$ teachers.
They give distinct functions because the input products $(cd,ab)$ can
take the values $(0,0),(1,0),(0,1)$, which determine all three coefficients.
This also gives a way to choose three informative examples when queries
are allowed. With passive sampling, three examples need not suffice.

**All 40 failed cached fits were identifiable.** Replaying R22 seeds
2201–2220 at 128 and 2048 examples reproduced the saved training and test
errors. Every matrix had rank three and the linear solver recovered the
teacher every time. The failure was in the bounded search.

On fresh seeds 2301–2320 the first three rows happened to be independent
in all 20 trials. Linear solving and early-exit enumeration both recovered
20/20 at every size. Times below are median microseconds per fit including
verification. Each row extends the same 20 prefixes.

| Examples | Linear | Enumeration | Cached | Cached recovered |
| ---: | ---: | ---: | ---: | ---: |
| 3 | 0.055 | 10.901 | 0.661 | 0/20 |
| 4 | 0.060 | 10.806 | 0.721 | 0/20 |
| 8 | 0.080 | 10.840 | 0.932 | 0/20 |
| 128 | 0.551 | 11.316 | 4.183 | 2/20 |
| 2048 | 8.021 | 18.064 | 53.862 | 4/20 |

Use the linear solver for this known noiseless tree. It abstains below
rank three, a case exercised in constructed tests only. These timings
include a scan of all labels, so verification grows with sample count
even when the first three examples suffice. R24 extends the tree below. Noisy labels
remain open. See [[Learning as decoding]].

> Julia: [R23 protocol](https://github.com/MathStruct/FiniteFields/blob/dev-danielb/research/finite_learning/r23_protocol.md),
> [solver](https://github.com/MathStruct/FiniteFields/blob/dev-danielb/research/finite_learning/r23_experiment.jl) and
> [measurements](https://github.com/MathStruct/FiniteFields/blob/dev-danielb/research/finite_learning/results/r23.csv).

## R24 · How many examples identify an eight-input tree?

In 100 noiseless GF(16) trials, nine examples always singled out the
teacher. At eight examples, six trials still admitted two distinct trees.
The difference matters when a learner has to decide whether to ask for
another label.

> Julia: [protocol](https://github.com/MathStruct/FiniteFields/blob/dev-danielb/research/finite_learning/r24_protocol.md),
> [solvers](https://github.com/MathStruct/FiniteFields/blob/dev-danielb/research/finite_learning/r24_experiment.jl),
> [raw results](https://github.com/MathStruct/FiniteFields/blob/dev-danielb/research/finite_learning/results/r24.csv).

Let $a,b,c,d$ be the four pairwise products of eight inputs. With the
pairing fixed, learn seven offsets in

$$
y=((a+u)(b+v)+w)((c+r)(d+s)+t)+h.
$$

Put $W=uv+w$ and $T=rs+t$. In the bases $(ab,b,a,1)$ and $(cd,d,c,1)$
the coefficient matrix is the outer product of $(1,u,v,W)$ and
$(1,r,s,T)$ with $h$ added to the bottom right entry. Every quadruple
of products is attainable by setting one factor per pair to one.
Evaluating on the Boolean cube determines every multilinear coefficient
by successive differences at zero and one. The first column and first row
therefore recover both vectors, then the constant recovers $h$. Distinct
tuples give distinct functions.

**Linear lifting** subtracts $abcd$ and solves for the remaining 15
coefficients independently. At full rank we reconstruct the offsets and
check every label, since a general coefficient matrix may violate the
product constraints. Below full rank this solver abstains.

**Exact counting** fixes each of the $16^3$ left triples in turn. Writing
$L=(a+u)(b+v)+w$, the remaining equation is

$$
y-Lcd=(Ld)r+(Lc)s+LT+h.
$$

A consistent system of rank $k$ contributes $16^{4-k}$ trees since
$t=T-rs$ is unique. Summing over disjoint triples counts all solutions.
Return the tree only when the sum is one.

Each recovery column counts exact fits out of 100 seeds. Times are median
microseconds per call, including abstentions.

| Rows | Trees per trial | Exact recovered | Lift recovered | Exact µs | Lift µs |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 6 | 8–45 | 0 | 0 | 434.3 | 0.49 |
| 7 | 1–6 | 24 | 0 | 496.5 | 0.60 |
| 8 | 1–2 | 94 | 0 | 560.9 | 0.74 |
| 9 | 1–1 | 100 | 0 | 616.9 | 0.86 |
| 12 | 1–1 | 100 | 0 | 808.2 | 1.30 |
| 15 | 1–1 | 100 | 92 | 996.6 | 1.82 |
| 16 | 1–1 | 100 | 100 | 1071.0 | 1.94 |
| 24 | 1–1 | 100 | 100 | 1621.0 | 2.83 |

When labels are cheap, try lifting first at 16 rows. When labels are
scarce, counting can certify uniqueness much earlier. At 15 rows all
teachers were unique even though eight linear systems lacked full rank.
Nine rows is an observed threshold for these seeds. Repeating a single
example leaves $16^6$ trees regardless of sample size.

## R25 · Can examples reveal which inputs interact?

With the eight raw inputs exposed and their grouping hidden, **16 examples
identified the function in all 100 trials and the grouping in 99**.
The learner still knows the balanced shape and R24 gate formula.

There are $7\cdot5\cdot3=105$ ways to pair eight labeled leaves and three
ways to pair the four resulting products. Ordering siblings by their
smallest leaf removes commutative duplicates. For each of the 315 layouts,
apply the R24 lift. Reject inconsistent systems and full-rank solutions
that fail substitution. If any consistent system has deficient rank,
abstain on both questions, since the lift alone cannot exclude that layout.

Otherwise the verified fits exhaust the possibilities. One fit certifies
the topology. One distinct function among the fits certifies prediction.
Compare functions on all 256 Boolean inputs. Each variable occurs once,
so each polynomial is affine in each variable separately. Its values at
zero and one determine each such slice, and repeating this argument in
all eight coordinates proves equality everywhere.

Counts out of 100 seeds from `research/finite_learning/results/r25.csv`,
generated by `bench_r25.jl` following `r25_protocol.md`. Known counts
recoveries with the layout supplied. Unresolved counts trials with at
least one consistent deficient layout. Search times exclude scoring.

| Rows | Known | Unresolved | Topology | Function | Median search µs |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 15 | 97 | 36 | 63 | 64 | 662.2 |
| 16 | 100 | 0 | 99 | 100 | 649.1 |
| 17 | 100 | 0 | 99 | 100 | 685.9 |
| 18 | 100 | 0 | 99 | 100 | 725.6 |
| 20 | 100 | 0 | 99 | 100 | 804.6 |
| 24 | 100 | 0 | 99 | 100 | 961.8 |
| 32 | 100 | 0 | 99 | 100 | 1278.3 |

Seed 2535 explains the persistent gap. Its right subtree has $r=s=0$,
so it computes $x_3 x_4 x_6 x_7+t$. All three pairings of those four
leaves give the same polynomial. Even observing every input could never
distinguish them. The 16-row result is empirical and the search cost
grows with the number of layouts.
