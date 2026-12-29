#comparison #characteristic-2

> On 24 fresh teachers, reversing the shape order preserved the recovery
> timing split. Reusing storage helped every fully paired teacher and
> slowed every half-paired teacher in both positions.

> Julia: [original evaluator](https://github.com/MathStruct/FiniteFields/blob/dev-danielb/research/finite_learning/r29_experiment.jl), [experiment](https://github.com/MathStruct/FiniteFields/blob/dev-danielb/research/finite_learning/r59_experiment.jl), [tests](https://github.com/MathStruct/FiniteFields/blob/dev-danielb/research/finite_learning/test_r60.jl), [protocol](https://github.com/MathStruct/FiniteFields/blob/dev-danielb/research/finite_learning/r60_protocol.md), [benchmark](https://github.com/MathStruct/FiniteFields/blob/dev-danielb/research/finite_learning/bench_r60.jl), [measurements](https://github.com/MathStruct/FiniteFields/blob/dev-danielb/research/finite_learning/results/r60.csv).

## Does running first explain the result?

In [[Reusing product tree evaluation storage]], half-paired teachers
always ran first. R60 uses seeds 6001–6006 and gives each teacher two
pairs in each shape position within its width. Each evaluator leads
one pair per position. The learner and both evaluators are unchanged.

Each entry below gives the median across six teachers of the percentage
change from the original evaluator to the workspace. For each teacher
we compare four-run medians overall and two-run medians per position.
Negative time changes mean faster execution.

| Leaves | Paired attachments | Recovery | Shape first | Shape second | Batch | Recovery bytes |
|---:|---:|---:|---:|---:|---:|---:|
| 256 | 4/8 | +6.08% | +6.29% | +5.96% | +9.21% | −91.19% |
| 256 | 8/8 | −8.15% | −7.86% | −8.52% | −8.58% | −95.33% |
| 512 | 4/8 | +6.64% | +6.52% | +6.55% | +10.16% | −93.66% |
| 512 | 8/8 | −9.75% | −9.83% | −9.89% | −10.52% | −95.05% |

All 192 recoveries matched the canonical teacher. Calls, rebuilds,
attempts and hits by rank, and early stops agreed within each teacher.
Both timers reported zero compilation time. All batches matched the
reference on 8,192 inputs and every workspace batch allocated zero bytes.

The split also appeared in the batch medians for both positions.
One of six fully paired 256-leaf teachers failed to speed up in the
first position on that shorter workload. The six processes shared a
host, and width order reversed together with shape order. The results
weaken a simple first-position explanation but leave the mechanism open.

Keep the original evaluator as the timing baseline. A follow-up could
change the topological order of independent gates while holding each
tree and its inputs fixed to test sensitivity to gate scheduling.
