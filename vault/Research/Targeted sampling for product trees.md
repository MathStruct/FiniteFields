#algorithm #example #characteristic-2

> R37 spent fewer oracle calls than R36 on 43 of 50 random trees and
> 35 of 50 combs. All 100 proposals passed deterministic verification.

> Julia: [learner](https://github.com/MathStruct/FiniteFields/blob/dev-danielb/research/finite_learning/r37_experiment.jl), [tests](https://github.com/MathStruct/FiniteFields/blob/dev-danielb/research/finite_learning/test_r37.jl), [protocol](https://github.com/MathStruct/FiniteFields/blob/dev-danielb/research/finite_learning/r37_protocol.md), [results](https://github.com/MathStruct/FiniteFields/blob/dev-danielb/research/finite_learning/results/r37.csv).
> Proof: [[Linear certificates for product trees]].

## When can one leaf stand in for a subtree?

Use the noiseless, nonzero-offset GF(16) trees from
[[Benchmarking linear product tree certificates]]. At a fixed input,
let $s$ be the change in a proposed subtree when adding one to a
representative leaf. For a leaf itself $s=1$. At a product gate
$LR+c$, a left representative gives $s_L R$ by distributivity.
If that vanishes, try $L s_R$ from the right. Skip the row when both
vanish. For a correct subtree, the path above it is affine in its
output because each leaf occurs once. Dividing the observed output
change by the nonzero scale therefore gives the coefficient of that
subtree. An incorrect grouping can invalidate this inference.

Start with three complete samples. When a sibling fit needs more
evidence, query representatives at further bases and cache each
base and single across retries. The protocol sets the evidence target
heuristically. Only the R36 certificate can accept a proposal. R33
handles failure. Discovery costs at most $24(n+1)$ calls because
each column has one base and at most $n$ singles.

## Paired results

Each row gives median total calls across ten seeds. Skipped singles
are the median number of unqueried leaves summed over visited bases
per R37 run. Wins count strictly lower totals than R36.

| Shape | Inputs | R36 | R37 | Skipped singles | Wins |
|---|---:|---:|---:|---:|---:|
| Random | 32 | 275 | 248 | 56.5 | 9 |
| Random | 64 | 661 | 609 | 162 | 7 |
| Random | 128 | 1494.5 | 1213 | 654.5 | 9 |
| Random | 256 | 3737.5 | 3054 | 1958 | 9 |
| Random | 512 | 7962.5 | 6230 | 6021.5 | 9 |
| Comb | 32 | 209 | 225 | 1 | 4 |
| Comb | 64 | 466 | 449 | 1 | 10 |
| Comb | 128 | 1043 | 1026 | 1 | 7 |
| Comb | 256 | 2067 | 2307 | 1 | 6 |
| Comb | 512 | 4628 | 4611 | 1 | 8 |

At 512 inputs the random median fell 21.8%. On combs the median
fell by only 17 calls. R37 also drops the 16 random spot checks
per replay-passing R29 candidate and changes the stopping rule.
The paired totals measure all those changes together. Visiting
more bases can outweigh the savings from skipping singles.
No trial needed fallback. These data establish neither a runtime
improvement nor a failure rate on other distributions.

One limitation of the 24-column cap is that the evidence target is
soft. Two leaves with zero derivatives throughout can pass the local
fit without an informative row. Raising the target cannot resolve that
case. The three-base root check also leaves later observations unused.
Both choices can admit poor proposals and increase fallback cost.
