#example #characteristic-2

> R46 avoided 34 of 116 exact fallbacks by growing the sample pool on demand.
> The largest savings came from trees with relatively few paired attachments.

> Julia: [experiment](https://github.com/MathStruct/FiniteFields/blob/dev-danielb/research/finite_learning/r46_experiment.jl), [tests](https://github.com/MathStruct/FiniteFields/blob/dev-danielb/research/finite_learning/test_r46.jl), [protocol](https://github.com/MathStruct/FiniteFields/blob/dev-danielb/research/finite_learning/r46_protocol.md), [benchmark](https://github.com/MathStruct/FiniteFields/blob/dev-danielb/research/finite_learning/bench_r46.jl), [paired results](https://github.com/MathStruct/FiniteFields/blob/dev-danielb/research/finite_learning/results/r46.csv).

## When to ask for more samples

Replay the 300 teachers in [[Paired attachments in product trees]] with
the same seeds and the same R44 choice of leaf evidence. If discovery
produces no tree or the tree fails [[Linear certificates for product trees]],
double the pool from 24 to 48 columns, then to 96. Each new column is
a random input with nonzero coordinates. The learner pays for its base
value and individual differences only as it needs them.

Restart the evidence targets at three through eight after each doubling.
Keep every previous discovery query and charge every certificate attempt.
Seed the extension generator from a copy of the learner's generator after
drawing the first 24 columns. This preserves the R44 random stream for
exact fallback. The benchmark checks the fallback cost against R45 whenever
fallback still occurs.

A larger pool cannot change a decision that stops before reaching the
new evidence if the preceding decisions also stay the same. In particular,
a rejected proposal can return unchanged and cost another verification.

## Results

All 300 recovered trees matched the canonical teacher. An independent
counter agreed with every reported total. The three column counts below
give the number of cases certified at each budget. Each row has 50 cases
across widths 32 through 512, using R45 seeds 4601 through 4610.

| Paired target | R44 calls | R46 calls | 24 | 48 | 96 | Exact fallback |
|---|---:|---:|---:|---:|---:|---:|
| 0% | 82,305 | 82,305 | 50 | 0 | 0 | 0 |
| 12.5% | 33,305,030 | 165,925 | 41 | 5 | 4 | 0 |
| 25% | 41,226,622 | 36,343,287 | 31 | 7 | 2 | 10 |
| 50% | 43,287,548 | 42,333,575 | 23 | 6 | 2 | 19 |
| 75% | 43,950,519 | 43,805,491 | 21 | 2 | 4 | 23 |
| 100% | 46,241,956 | 46,720,199 | 18 | 2 | 0 | 30 |

On the 200 intermediate cases, calls fell from 161,769,719 to 122,648,278
(24.2%). R46 won 32, tied 116 and lost 52. The 12.5% group alone saved
33,139,105 calls. On the controls, all 50 pure combs tied. Fully paired
attachments gave two wins, 18 ties and 30 losses.

Across all cases the total fell from 208,093,980 to 169,450,782. Each
remaining fallback cost more overall than R44 because of the extra work
before fallback. Of the 82 remaining fallbacks, 40 were at width 512.
The shared seeds and selected family limit generalization. Keep
[[Targeted sampling for product trees]] as the default. A next experiment
could measure how often new columns provide informative rows for stalled
merges before trying a larger budget.
