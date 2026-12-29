#comparison #characteristic-2

> A private evaluation vector removed all measured batch allocations.
> Recovery ran faster on fully paired teachers and slower on half-paired ones.

> Julia: [original evaluator](https://github.com/MathStruct/FiniteFields/blob/dev-danielb/research/finite_learning/r29_experiment.jl), [experiment](https://github.com/MathStruct/FiniteFields/blob/dev-danielb/research/finite_learning/r59_experiment.jl), [tests](https://github.com/MathStruct/FiniteFields/blob/dev-danielb/research/finite_learning/test_r59.jl), [protocol](https://github.com/MathStruct/FiniteFields/blob/dev-danielb/research/finite_learning/r59_protocol.md), [benchmark](https://github.com/MathStruct/FiniteFields/blob/dev-danielb/research/finite_learning/bench_r59.jl), [measurements](https://github.com/MathStruct/FiniteFields/blob/dev-danielb/research/finite_learning/results/r59.csv).

## What the workspace changes

R59 keeps the learner from [[Capturing the mixed derivative by value]].
In the original teacher, each probe copies the input and appends one
value per gate. The new oracle reserves $2n-1$ slots once. Each probe
overwrites the first $n$ slots and then writes gate $k$ at $n+k$.
Since children precede parents, induction over gates gives the same
values as the original evaluator, independent of the previous probe.
This assumes a valid, unchanged Tree29 and serial use. Each concurrent
caller would need a separate workspace.

## Allocation and time

The 24 teachers follow [[Timing wider partner searches for product trees]].
Each batch of 8,192 random probes matched the original evaluator exactly.
With construction excluded, allocated bytes per probe fell from 1,056
at 256 leaves and 2,064 at 512 leaves to zero in every R59 batch.
Full fallback includes fresh oracle construction. Median paired allocated
bytes fell **90.97%** and **93.78%** respectively. These are cumulative
allocations, not peak memory.

All 144 recoveries matched the canonical teacher and archived R58 calls,
rebuilds and attempts. Hits and attempts by rank and early stops agreed
between versions. Both timers recorded zero compilation time.

Median paired recovery time fell 0.71% at 256 leaves and 1.08% at 512.
The pooled medians hide a split. The following exploratory comparison
uses six teachers per row and ratios of three-run medians.

| Leaves | Paired attachments | Batch time change | Recovery time change | Faster recoveries |
|---:|---:|---:|---:|---:|
| 256 | 4/8 | +8.59% | +6.02% | 0/6 |
| 256 | 8/8 | −8.15% | −7.18% | 6/6 |
| 512 | 4/8 | +10.39% | +6.90% | 0/6 |
| 512 | 8/8 | −10.12% | −10.04% | 6/6 |

The batch uses independent inputs, so its time cannot be subtracted
from recovery time. Evaluator order alternated, but every seed process
ran 4/8 before 8/8 and processes shared the host. A counterbalanced
replay on fresh seeds could test whether the split follows tree shape
or execution order. Keep the existing evaluator as the timing baseline.
