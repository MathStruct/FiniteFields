#comparison #characteristic-2

> R56 measures elapsed time and cumulative allocations for the three budgets
> from [[Wider partner search for product trees]] on 24 fresh teachers.

> Julia: [recovery](https://github.com/MathStruct/FiniteFields/blob/dev-danielb/research/finite_learning/r33_experiment.jl), [experiment](https://github.com/MathStruct/FiniteFields/blob/dev-danielb/research/finite_learning/r54_experiment.jl), [tests](https://github.com/MathStruct/FiniteFields/blob/dev-danielb/research/finite_learning/test_r56.jl), [protocol](https://github.com/MathStruct/FiniteFields/blob/dev-danielb/research/finite_learning/r56_protocol.md), [benchmark](https://github.com/MathStruct/FiniteFields/blob/dev-danielb/research/finite_learning/bench_r56.jl), [measurements](https://github.com/MathStruct/FiniteFields/blob/dev-danielb/research/finite_learning/results/r56.csv).

## Paired measurements

Use seeds 5601–5606 for each width and each of two attachment mixes
from [[Paired attachments in product trees]]. Half or all of the leaves
after the initial pair are assigned to pairs, rounded down to whole
pairs. Run [[Partial partner rows for product trees]] directly on every
teacher. These measurements cover recovery alone. They cannot estimate
how often discovery would need it.

Each seed ran in a separate Julia process pinned to one CPU. The six
processes shared the machine. Rotate the three budgets through all three
positions, then take the median of the three runs per teacher and budget.
The table reports medians across the twelve teachers per width for time
and allocated GB, and totals for calls and full rebuilds. Allocations
include reclaimed memory and do not measure peak usage.
The last budget in a round runs first in the next, so carryover is
possible. Each round covers all six budget orders across seeds. At 512
leaves all partners ran fastest in every individual round.

| Leaves | Cap | Seconds | GB allocated | Calls | Full rebuilds |
|---:|---:|---:|---:|---:|---:|
| 256 | 16 | 0.4275 | 0.518 | 4,339,767 | 166 |
| 256 | 64 | 0.4151 | 0.671 | 3,530,313 | 84 |
| 256 | All | 0.3726 | 0.702 | 2,784,172 | 4 |
| 512 | 16 | 10.3467 | 6.714 | 36,376,210 | 522 |
| 512 | 64 | 9.7147 | 6.859 | 32,788,188 | 420 |
| 512 | All | 4.0539 | 7.536 | 20,345,346 | 4 |

All 216 recoveries matched the canonical teacher. Calls, full rebuilds
and allocated bytes repeated exactly for each teacher and budget.
The archive omits compilation time. A separate Julia replay with
`t.compile_time` printed after the same warmup reported zero for the
first measured configuration of each seed, including 19 full rebuilds
on seed 5601. This check used one process for all six configurations.

## Which budget helps?

Compute ratios within each teacher before taking the median. Dividing
the two column medians above would compare different teachers.

- At 256 leaves, searching all partners saved calls on all twelve
  teachers against sixteen. Only six ran faster. Median paired time
  rose 0.55% and allocated bytes rose 49.15%.
- At 512 leaves, searching all partners beat both caps on time and
  calls for all twelve teachers. Median paired time fell 61.52% against
  sixteen and 61.46% against 64. Against sixteen, allocated bytes rose
  14.16% overall. The median change was +30.61% for half paired and
  −8.96% for fully paired attachments.

For these 512-leaf workloads, prefer all partners when elapsed time
matters. At 256 leaves retain sixteen when allocation pressure matters.
The sample leaves the crossover unresolved. A next experiment could
reuse move buffers between partner attempts and check that every
chosen move and oracle count stays identical.
