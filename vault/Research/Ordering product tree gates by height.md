#comparison #characteristic-2

> Evaluating all leaf pairs first slowed both evaluators on all 24 trees.
> Reusing storage still helped fully paired trees and slowed half-paired trees.

> Julia: [original evaluator](https://github.com/MathStruct/FiniteFields/blob/dev-danielb/research/finite_learning/r29_experiment.jl), [experiment](https://github.com/MathStruct/FiniteFields/blob/dev-danielb/research/finite_learning/r61_experiment.jl), [tests](https://github.com/MathStruct/FiniteFields/blob/dev-danielb/research/finite_learning/test_r61.jl), [protocol](https://github.com/MathStruct/FiniteFields/blob/dev-danielb/research/finite_learning/r61_protocol.md), [benchmark](https://github.com/MathStruct/FiniteFields/blob/dev-danielb/research/finite_learning/bench_r61.jl), [measurements](https://github.com/MathStruct/FiniteFields/blob/dev-danielb/research/finite_learning/results/r61.csv), [analysis](https://github.com/MathStruct/FiniteFields/blob/dev-danielb/research/finite_learning/analyze_r61.py).

## Does gate order explain the split?

R61 reuses the 24 teachers from [[Counterbalancing product tree evaluation order]].
In the original order each side pair is evaluated just before it joins the
spine. Give leaves height zero and gates one plus the larger child height.
Stable sorting by height moves every side pair to the front. Each child
still precedes its parent. Remapping gate references and carrying offsets
with gates therefore preserves every gate value by induction.

R58 grows a copy of the input. R59 reuses a fixed buffer. Each combination
of order and evaluator occupied each timing position once per teacher.
Sorting was outside the timer. All 384 recoveries matched the original
canonical trees. Calls, full rebuilds, tries, hits and early stops agreed
within each teacher. Every batch matched the original 8,192 outputs.
Both compilation columns were zero throughout.

## Timing changes

Each cell gives the median percentage change across six seeds after taking
four-run medians per teacher and treatment. Positive means slower. The first
two columns compare height order with original order. The last two compare
R59 with R58 within one order.

| Measurement | Leaves | Paired | Height R58 | Height R59 | R59 original | R59 height |
|---|---:|---:|---:|---:|---:|---:|
| Recovery | 256 | 4/8 | +11.23 | +5.91 | +5.73 | +0.75 |
| Recovery | 256 | 8/8 | +19.58 | +20.68 | −7.56 | −6.99 |
| Recovery | 512 | 4/8 | +12.24 | +6.68 | +6.52 | +1.28 |
| Recovery | 512 | 8/8 | +19.66 | +25.21 | −9.98 | −6.09 |
| Batch | 256 | 4/8 | +15.20 | +8.13 | +9.12 | +2.23 |
| Batch | 256 | 8/8 | +22.81 | +25.18 | −8.62 | −6.86 |
| Batch | 512 | 4/8 | +15.77 | +8.46 | +10.61 | +3.58 |
| Batch | 512 | 8/8 | +24.80 | +30.58 | −10.26 | −6.03 |

Keep the original order and R58 timing baseline. Height order narrowed
the storage penalty on half-paired trees because R58 slowed more.
All six teachers in every cell agreed on direction. These measurements
cover one machine with concurrent workers. Moving the pairs changes both
the spacing of dependent operations and the locations of intermediate
values, so the timings alone cannot distinguish those effects.
