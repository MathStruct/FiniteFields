#example #characteristic-2

> A majority of zero derivatives triggered stronger checks on nine fresh
> random trees and no combs. All nine cost more. Keep R37.

> Julia: [experiment](https://github.com/MathStruct/FiniteFields/blob/dev-danielb/research/finite_learning/r43_experiment.jl), [tests](https://github.com/MathStruct/FiniteFields/blob/dev-danielb/research/finite_learning/test_r43.jl), [protocol](https://github.com/MathStruct/FiniteFields/blob/dev-danielb/research/finite_learning/r43_protocol.md), [benchmark](https://github.com/MathStruct/FiniteFields/blob/dev-danielb/research/finite_learning/bench_r43.jl), [paired results](https://github.com/MathStruct/FiniteFields/blob/dev-danielb/research/finite_learning/results/r43.csv).

## Can three cached samples predict when to check leaf pairs more closely?

[[Evidence for leaf pairs in product trees]] found that floor five saved
calls in aggregate on combs. R43 counts zeros among the first $3n$
single-coordinate differences already cached by [[Targeted sampling for product trees]].
A strict majority selects floor five for leaf pairs throughout discovery.
Otherwise the learner keeps floor three. Neither shape nor seed enters the rule.

| Cases | Floor 3 | Floor 5 | Selector | Wins / ties / losses vs 3 |
|---|---:|---:|---:|---:|
| Archived random | 114778 | 119333 | 115801 | 0 / 46 / 4 |
| Archived comb | 85281 | 83460 | 85281 | 0 / 50 / 0 |
| Fresh random | 112119 | 117783 | 112979 | 0 / 41 / 9 |
| Fresh comb | 83997 | 81673 | 83997 | 0 / 50 / 0 |

Each row sums calls across ten seeds at each of five widths. On fresh
seeds the selector used 196,976 calls against 196,116 for R37 (+0.44%).
All 600 reconstructions matched the teacher canonically. All 200 selector
runs used $3n-2$ certificate calls and zero fallback calls.

## Why the comb intuition failed

In the R29 generator each new comb gate multiplies the running subtree
by one fresh leaf and adds a constant. A unit change in an earlier leaf
therefore propagates through that gate multiplied by the fresh leaf.
All sampled leaf values are nonzero. Even if the running subtree vanishes,
only the derivative for the newly attached leaf vanishes at that gate.
The earlier derivatives survive. A zero in a branching tree can instead
suppress the derivatives of a whole sibling subtree.

The result rules out this particular decision rule on these cases.
A test of low sparsity as a signal would need a new evaluation set.
