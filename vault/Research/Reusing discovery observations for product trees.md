#algorithm #proof #characteristic-2

> R38 reused discovery calls in 13 of 100 trials. At 128 inputs and
> above, every trial needed a fresh verification point.

> Julia: [learner](https://github.com/MathStruct/FiniteFields/blob/dev-danielb/research/finite_learning/r38_experiment.jl), [tests](https://github.com/MathStruct/FiniteFields/blob/dev-danielb/research/finite_learning/test_r38.jl), [protocol](https://github.com/MathStruct/FiniteFields/blob/dev-danielb/research/finite_learning/r38_protocol.md), [results](https://github.com/MathStruct/FiniteFields/blob/dev-danielb/research/finite_learning/results/r38.csv), [baseline](https://github.com/MathStruct/FiniteFields/blob/dev-danielb/research/finite_learning/results/r37.csv).
> Proof below uses [[Linear certificates for product trees]].

## Which observations can count twice?

Keep the noiseless GF(16) model and discovery procedure of
[[Targeted sampling for product trees]]. Evaluate the candidate locally
on each queried base. Its leaves are nonzero by construction. Require
every nonroot gate to be nonzero too, so every path derivative is
nonzero. Among qualifying bases choose the first with the most cached
singles. If none qualifies, use R36's constructed live point.

At a selected base $x$, discovery stored $y=f(x)$ and, for each probed
leaf, $d_i=f(x+e_i)+y$. Hence $y+d_i=f(x+e_i)$ in characteristic two.
Compare these values with the candidate exactly as in R36. Query every
missing single and every required pair. The noiseless teacher gives the
same answers whether the base was chosen adaptively or in advance, so
R35 still applies. Rejection or missing proposals still invoke R33.
For a passing proposal with $s$ cached singles at the chosen base,
verification needs $3n-2-(1+s)$ new calls.

## Why reuse becomes rare

Fix a shape and one nonzero input vector independent of the teacher.
Assume independent uniform nonzero gate offsets as in the benchmark
model. Reveal the teacher's nonroot offsets from children to parents.
Conditional on survival so far, both children are nonzero. Exactly one
of 15 offsets cancels their product. Thus the chance of a live teacher
point is $(14/15)^{n-2}$. Acceptance at a cached point requires teacher
liveness because the singles match. A union bound over all 24 pre-drawn
columns gives

$$
\Pr(\text{accept at a cached point}) \le \min(1,24(14/15)^{n-2}).
$$

This is below 0.41% at 128 inputs. The bound allows adaptive column
selection and shared offsets across columns. It averages over teachers
and does not bound the probability for an arbitrary fixed teacher.

## Paired measurements

Each cell covers ten seeds. Savings are R37 calls minus R38 calls.
All 100 discovery counts matched. All trees were recovered exactly
without fallback. The other 87 trials tied and none used more calls.

| Inputs | Random wins | Random median saved | Comb wins | Comb median saved | Total saved |
|---:|---:|---:|---:|---:|---:|
| 32 | 7 | 29 | 3 | 0 | 294 |
| 64 | 3 | 0 | 0 | 0 | 121 |
| 128 | 0 | 0 | 0 | 0 | 0 |
| 256 | 0 | 0 | 0 | 0 | 0 |
| 512 | 0 | 0 | 0 | 0 | 0 |

The 415 saved calls exclude local evaluation time. For large trees
the data favor keeping R37 and investigating discovery costs directly.
