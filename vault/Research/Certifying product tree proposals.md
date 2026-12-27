#algorithm #example #characteristic-2

> R34 recovered all 100 nonzero-offset teachers using fewer queries than
> R33 in every paired trial. At 512 inputs the median fell by a factor
> of 30.4 for random trees and 28.0 for combs.

> Julia: [learner](https://github.com/MathStruct/FiniteFields/blob/dev-danielb/research/finite_learning/r34_experiment.jl), [tests](https://github.com/MathStruct/FiniteFields/blob/dev-danielb/research/finite_learning/test_r34.jl), [measurements](https://github.com/MathStruct/FiniteFields/blob/dev-danielb/research/finite_learning/results/r34.csv).
> Proofs: [[Certifying read-once product trees]] and [[Learning product trees with nonzero offsets]].

## When can discovery stop?

Assume a noiseless read-once product tree over $\mathbb F_{16}$ with all
gate offsets nonzero. Run [[Recovering unbalanced product trees]] unchanged,
including the 24-point cap and the 16 spot checks per surviving proposal.
If discovery returns a tree, construct a live input for that proposal.

Choose a nonzero root target different from its offset. At each gate the
required product $p$ is its target plus its offset, hence nonzero. Choose
a nonzero left value $v$ so that $v$ and $p/v$ differ from their respective
child offsets (use zero at leaves). At most two of 15 choices are excluded.
Recursing gives nonzero sibling values along every path.

Compare both functions at that input and after adding one to each single
coordinate and each unordered pair. Agreement makes the input live for
the teacher too, so R30 proves equality. Every teacher gate survives
flattening, hence this recovers the layout up to sibling order as well.
A mismatch or missing proposal starts R33 from scratch. This preserves
the expected cubic query bound under independent random draws. Discovery
costs at most $24(n+1)+23\cdot16$ calls and verification at most
$1+n(n+1)/2$. The quadratic bound for successful proposals concerns
queries alone. Each tree evaluation still takes linear work.

## Median oracle calls

| Inputs | Random R33 | Random R34 | Comb R33 | Comb R34 |
|---:|---:|---:|---:|---:|
| 32 | 3,579 | 710 | 3,541.5 | 644 |
| 64 | 18,501 | 2,552 | 17,121.5 | 2,357 |
| 128 | 98,573.5 | 9,369.5 | 95,871 | 8,918 |
| 256 | 593,154.5 | 35,868.5 | 572,977.5 | 34,198 |
| 512 | 4,193,912.5 | 137,757.5 | 3,760,814.5 | 134,423 |

The ten seeds per cell repeat [[Benchmarking exact product tree recovery]].
All discovery counts matched the archived R29 runs. No fallback occurred,
so these trials measure the successful path only. Tests separately force
absent and incorrect proposals. One pair of four-input trees agrees on
the base and every single probe but fails the pair check.

At 512 inputs certification alone costs 131,329 calls. Whether a smaller
deterministic set of pairs suffices under the nonzero promise remains open.
