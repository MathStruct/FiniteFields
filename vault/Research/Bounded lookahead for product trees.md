#comparison #characteristic-2

> Computing side pairs four attachments early reduced median recovery
> time on every tested tree with both evaluators. The learner made
> the same number of calls throughout.

> Julia: [original evaluator](https://github.com/MathStruct/FiniteFields/blob/dev-danielb/research/finite_learning/r29_experiment.jl), [experiment](https://github.com/MathStruct/FiniteFields/blob/dev-danielb/research/finite_learning/r62_experiment.jl), [tests](https://github.com/MathStruct/FiniteFields/blob/dev-danielb/research/finite_learning/test_r62.jl), [protocol](https://github.com/MathStruct/FiniteFields/blob/dev-danielb/research/finite_learning/r62_protocol.md), [benchmark](https://github.com/MathStruct/FiniteFields/blob/dev-danielb/research/finite_learning/bench_r62.jl), [measurements](https://github.com/MathStruct/FiniteFields/blob/dev-danielb/research/finite_learning/results/r62.csv), [analysis](https://github.com/MathStruct/FiniteFields/blob/dev-danielb/research/finite_learning/analyze_r62.py).

## How early should a side pair run?

In [[Paired attachments in product trees]], a chain of product gates
starts with two leaves. Each new gate multiplies the running result
by one leaf or by a pair of leaves with its own offset, then adds a
gate offset. The pair can be computed independently of the running
result. [[Ordering product tree gates by height]] moved every pair to
the front and slowed recovery. R62 tests shorter distances.

Number the attachments from one. With distance $d$, evaluate the side
pair for attachment $s$ just before attachment $\max(1,s-d)$, preserving
the order of ties. Count single-leaf attachments too. For three paired
attachments, write $P_i$ for a pair and $S_i$ for its consuming gate.
After the initial gate, the schedules begin as follows.

| Distance | Execution order |
|---:|---|
| 0 | $P_1,S_1,P_2,S_2,P_3,S_3$ |
| 1 | $P_1,P_2,S_1,P_3,S_2,S_3$ |
| 2 | $P_1,P_2,P_3,S_1,S_2,S_3$ |

Only leaf pairs move. They precede their consumers and the chain stays
in order. Renumbering references and moving each offset with its gate
therefore preserves outputs by induction. The implementation assumes
the generator’s original order.

## Measurements

R58 grows a copy of the input. R59 reuses a private buffer. Each runs
the same direct R58 learner with all partners on the 24 R60 teachers.
The batch timer covers 8,192 evaluations. Recovery includes construction
of the evaluator. Both use prebuilt schedules. Every distance occupied
each position once within its evaluator. Evaluator order and distance
rotation share a parity rule, so an interaction between order and position
could affect small differences. Six processes shared the host.

Each cell gives the median percentage change versus distance zero over
six seeds, with faster teachers in parentheses. Each teacher contributes
one ratio of four-run medians. Negative means faster. The fraction is
the target share of remaining leaves assigned to pairs.

| Timer | Leaves | Paired | Evaluator | 1 | 2 | 4 |
|---|---:|---:|---|---:|---:|---:|
| Batch | 256 | 4/8 | R58 | -3.07% (6) | -2.99% (6) | -3.76% (6) |
| Batch | 256 | 4/8 | R59 | -1.12% (6) | -1.11% (6) | -0.80% (6) |
| Batch | 256 | 8/8 | R58 | -2.37% (6) | -5.19% (6) | -5.46% (6) |
| Batch | 256 | 8/8 | R59 | -4.55% (6) | -2.23% (6) | -2.94% (6) |
| Batch | 512 | 4/8 | R58 | -2.84% (6) | -3.01% (6) | -3.71% (6) |
| Batch | 512 | 4/8 | R59 | -1.29% (6) | -1.22% (6) | -1.18% (6) |
| Batch | 512 | 8/8 | R58 | -2.37% (6) | -5.15% (6) | -5.60% (6) |
| Batch | 512 | 8/8 | R59 | +2.03% (0) | -0.58% (6) | -1.57% (6) |
| Recovery | 256 | 4/8 | R58 | -1.92% (6) | -2.22% (6) | -2.77% (6) |
| Recovery | 256 | 4/8 | R59 | -1.01% (6) | -0.99% (6) | -1.06% (6) |
| Recovery | 256 | 8/8 | R58 | -1.55% (6) | -3.78% (6) | -4.33% (6) |
| Recovery | 256 | 8/8 | R59 | -3.14% (6) | -1.51% (6) | -2.26% (6) |
| Recovery | 512 | 4/8 | R58 | -2.40% (6) | -2.30% (6) | -2.70% (6) |
| Recovery | 512 | 4/8 | R59 | -0.99% (6) | -0.87% (6) | -1.02% (6) |
| Recovery | 512 | 8/8 | R58 | -1.43% (6) | -3.90% (6) | -3.99% (6) |
| Recovery | 512 | 8/8 | R59 | +1.02% (0) | -0.94% (6) | -1.44% (6) |

## What to use

All 768 recoveries matched the canonical teacher. All batches matched
the original evaluator. Calls, full reconstructions and partner attempts
matched R61. Within each teacher the learner also reproduced hits and
early stops. Neither timer recorded compilation.

For repeated evaluation of these trees, try distance four first. With
the original evaluator it had the largest median recovery gain in each
group, from 2.70% to 4.33%. With reusable storage the gain ranged from
1.02% to 2.26%. Distance two also improved all 24 teachers with both
evaluators. Distance one slowed every fully paired 512-leaf teacher with
reusable storage, despite helping at 256 leaves.

Keep the original order as the historical timing baseline. These data
cover one CPU, two shapes and reused seeds. They do not establish an
optimal distance or a speedup for an external oracle. For guidance on
choosing the learner, see [[How to recover a product tree]].
