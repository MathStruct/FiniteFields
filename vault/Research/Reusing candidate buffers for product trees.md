#comparison #characteristic-2

> R57 reuses one ordered list of moves throughout each recovery.
> Allocation savings stayed below 0.02% on every R56 teacher.

> Julia: [recovery](https://github.com/MathStruct/FiniteFields/blob/dev-danielb/research/finite_learning/r33_experiment.jl), [experiment](https://github.com/MathStruct/FiniteFields/blob/dev-danielb/research/finite_learning/r57_experiment.jl), [tests](https://github.com/MathStruct/FiniteFields/blob/dev-danielb/research/finite_learning/test_r57.jl), [protocol](https://github.com/MathStruct/FiniteFields/blob/dev-danielb/research/finite_learning/r57_protocol.md), [benchmark](https://github.com/MathStruct/FiniteFields/blob/dev-danielb/research/finite_learning/bench_r57.jl), [measurements](https://github.com/MathStruct/FiniteFields/blob/dev-danielb/research/finite_learning/results/r57.csv).
> Julia: [allocation profile](https://github.com/MathStruct/FiniteFields/blob/dev-danielb/research/finite_learning/profile_r57.jl).

## What changes

In [[Partial partner rows for product trees]], each partner starts with
a fresh list of admissible increments. R57 reserves space for the 225
ordered pairs of nonzero field elements once per search. It clears the
list before each partner and applies the same two derivative checks in
the same order. Both checks use the mixed derivative $b_{ij}$ stored in
`row[j]` by `tryrow50`. Filtering preserves order, so the first surviving
move is unchanged. No reference to the list escapes the search.

## Paired replay

Use all eligible partners on the 24 teachers from
[[Timing wider partner searches for product trees]]. All 144 runs
recovered the canonical teacher and matched the archived calls and full
rebuilds. Both versions agreed on attempts and hits by rank and early
stops. Recorded compilation time was zero throughout.

| Leaves | Median paired change in bytes | Median paired change in time | Faster teachers |
|---:|---:|---:|---:|
| 256 | −0.0120% | −0.69% | 12/12 |
| 512 | −0.0072% | −0.52% | 11/12 |

Each comparison uses the ratio of three-run medians per teacher.
Allocated bytes fell on all 24. Processes shared the host and the time
differences were small. Keep R37 as the default.

On seed 5601 with half paired attachments at width 256, the largest
sampled allocation site was the predicate inside `filter!` in
`retarget54` (201,344 sampled bytes at rate 0.0002). A follow-up could
test whether passing the mixed derivative as a fixed local value avoids
boxing it in the closure. The profile alone does not establish the cause.
