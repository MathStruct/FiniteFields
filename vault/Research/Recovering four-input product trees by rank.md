#algorithm #characteristic-2

> All 40 cached search failures in R22 had enough information for exact recovery.
> Three independent equations determine the noiseless GF(16) teacher.

> Julia: [protocol](https://github.com/MathStruct/FiniteFields/blob/3bb9e4a/research/finite_learning/r23_protocol.md), [solver](https://github.com/MathStruct/FiniteFields/blob/3bb9e4a/research/finite_learning/r23_experiment.jl),
> [benchmark](https://github.com/MathStruct/FiniteFields/blob/3bb9e4a/research/finite_learning/bench_r23.jl), [results](https://github.com/MathStruct/FiniteFields/blob/3bb9e4a/research/finite_learning/results/r23.csv).

## R23 · Why cached search missed the GF(16) trees

For the [[What scales in finite-field learning|R22]] tree $y=(ab+u)(cd+v)+w$, expand the product and move the known term left.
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
even when the first three examples suffice. See [[Counting eight-input product trees]] for eight inputs. Noisy labels
remain open. See [[Learning as decoding]].
