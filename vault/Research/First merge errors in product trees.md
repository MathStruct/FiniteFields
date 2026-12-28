#example #characteristic-2

> Every stalled initial proposal in 100 paired trials first joined non-siblings.
> At 512 inputs both settings stalled on all 20 teachers.

> Julia: [diagnostic](https://github.com/MathStruct/FiniteFields/blob/dev-danielb/research/finite_learning/r41_experiment.jl), [tests](https://github.com/MathStruct/FiniteFields/blob/dev-danielb/research/finite_learning/test_r41.jl), [protocol](https://github.com/MathStruct/FiniteFields/blob/dev-danielb/research/finite_learning/r41_protocol.md), [benchmark](https://github.com/MathStruct/FiniteFields/blob/dev-danielb/research/finite_learning/bench_r41.jl), [paired traces](https://github.com/MathStruct/FiniteFields/blob/dev-danielb/research/finite_learning/results/r41.csv).

## Where does the first proposal go wrong?

Replay [[Two initial samples for product trees]] and [[Targeted sampling for product trees]]
with their original evidence targets of two and three respectively. Both can probe
additional columns. Each width uses ten random trees and ten combs with nonzero
gate offsets over $\mathbb F_{16}$. Stop before retries or certification.

After discovery, map proposed nodes to teacher nodes starting from labelled leaves.
Check for a common parent before checking the two child offsets. This accepts
swapped siblings and independent merges in either order. Stop labelling at the
first mismatch because later decisions may depend on it. Check the root offset
separately. All 52 completed proposals matched the teacher canonically.

| Inputs | Exact at two | Exact at three | First error joins two leaves at two | At three |
|---:|---:|---:|---:|---:|
| 32 | 10 | 20 | 6 | 0 |
| 64 | 0 | 13 | 10 | 1 |
| 128 | 0 | 8 | 11 | 6 |
| 256 | 0 | 1 | 11 | 12 |
| 512 | 0 | 0 | 15 | 14 |

Of the 90 stalls at two, the first incorrect pair contained zero, one or two
internal children in 53, 35 and 2 cases respectively. At three the corresponding
counts were 33, 15 and 10. No stall began with a wrong offset or an exhausted
search after a correct prefix.

Raising the target preserved all ten successes and recovered 32 more. Among
the 58 remaining paired stalls, the first error moved later on 26 of 29 random
trees and only 4 of 29 combs. The other 28 retained the same step, possibly
with different pairs. On the ten 512-input combs the first error occurred at
step one in all ten two-row runs and nine three-row runs.

This suggests testing extra evidence before accepting leaf pairs, especially
on wide trees. The traces cannot establish whether a single correction would
suffice or how many further mistakes [[Selective retries for product trees]]
would encounter.
