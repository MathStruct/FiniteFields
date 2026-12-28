#algorithm #characteristic-2

> With known input pairs, exact counting identified all 100 teachers at nine examples.
> Linear lifting reached the same result at sixteen examples.

> Julia: [protocol](https://github.com/MathStruct/FiniteFields/blob/3bb9e4a/research/finite_learning/r24_protocol.md), [solver](https://github.com/MathStruct/FiniteFields/blob/3bb9e4a/research/finite_learning/r24_experiment.jl),
> [benchmark](https://github.com/MathStruct/FiniteFields/blob/3bb9e4a/research/finite_learning/bench_r24.jl), [results](https://github.com/MathStruct/FiniteFields/blob/3bb9e4a/research/finite_learning/results/r24.csv).

## R24 · How many examples identify an eight-input tree?

In 100 noiseless GF(16) trials, nine examples always singled out the
teacher. At eight examples, six trials still admitted two distinct trees.
The difference matters when a learner has to decide whether to ask for
another label.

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
