#example #characteristic-2

> Deferring pairs of leaves with no informative probes delayed the first
> error in 35 cases. The same 82 teachers still needed exact fallback.

> Julia: [experiment](https://github.com/MathStruct/FiniteFields/blob/dev-danielb/research/finite_learning/r48_experiment.jl), [tests](https://github.com/MathStruct/FiniteFields/blob/dev-danielb/research/finite_learning/test_r48.jl), [protocol](https://github.com/MathStruct/FiniteFields/blob/dev-danielb/research/finite_learning/r48_protocol.md), [benchmark](https://github.com/MathStruct/FiniteFields/blob/dev-danielb/research/finite_learning/bench_r48.jl), [diagnostic results](https://github.com/MathStruct/FiniteFields/blob/dev-danielb/research/finite_learning/results/r48.csv).

## The choice at each merge

[[Evidence at failed product tree merges]] found 41 first errors where
neither side supplied a nonzero normalized derivative. For two leaves
both offsets are fixed at zero. If both derivatives vanish throughout
the pool, every equation in the fit holds regardless of siblinghood.

R48 remembers the first such fitting leaf pair, continues the usual
scan and chooses the first other fit. If none exists, it uses the
remembered pair. Internal nodes follow the original rule. Within a
proposal the same two node IDs have fixed data, so rejected pairs can
be skipped. The leaf evidence target is at least three. A successful
leaf fit has therefore either encountered a nonzero derivative or
exhausted the pool. Reading back through the first nonzero derivative
or the end uses only cached probes.

## Paired replay

Both arms used the 300 teachers and seeds from [[Paired attachments in product trees]]
and the 24, 48 and 96 column budgets from [[Growing the sample budget for product trees]].
The control reproduced every archived discovery, certificate and fallback
count. Both arms recovered every canonical tree. The same 218 cases
finished by certification at the same budgets. On the other 82, both
final attempts first joined unrelated nodes. Neither arm stalled with a
correct prefix or first failed on an offset.

| Inputs | Fallbacks per 60 | First error later | Same step | Earlier | Change in calls |
|---:|---:|---:|---:|---:|---:|
| 32 | 0 | 0 | 0 | 0 | 0 |
| 64 | 0 | 0 | 0 | 0 | 0 |
| 128 | 13 | 2 | 10 | 1 | −36 |
| 256 | 29 | 12 | 17 | 0 | +172 |
| 512 | 40 | 21 | 19 | 0 | +17 |
| Total | 82 | 35 | 46 | 1 | +153 |

All 35 delays came from the 41 zero-evidence cases identified in R47.
The other six failed at the same step. Step counts do not identify
the pair. For example, at 256 inputs, four eighths and seed 4607,
the first wrong merge moved from step 3 to 13, yet discovery cost
26 more calls and fallback cost the same 661,406 calls.

Deferral won 22 comparisons, tied 255 and lost 23. Calls rose from
169,450,782 to 169,450,935. Keep the existing learner unchanged.
This retrospective test reuses the cases that motivated the rule.

## Next question

Exact fallback alone used 166,994,202 calls in each arm. Could R33
stop comparing records on the first unequal component during bisection,
completing the final unequal record only when needed for retargeting?
Check identical decisions and oracle totals on the same fallback cases
against [[Benchmarking exact product tree recovery]].
