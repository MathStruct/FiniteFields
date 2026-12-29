#algorithm #characteristic-2

> R63 recovered 54 fresh product trees exactly with 62.85% fewer total
> oracle calls than R37. All 33 fallback cases improved. The other 21 tied.

> Julia: [learner](https://github.com/MathStruct/FiniteFields/blob/dev-danielb/research/finite_learning/r63_experiment.jl), [protocol](https://github.com/MathStruct/FiniteFields/blob/dev-danielb/research/finite_learning/r63_protocol.md), [paired benchmark](https://github.com/MathStruct/FiniteFields/blob/dev-danielb/research/finite_learning/bench_r63.jl), [results](https://github.com/MathStruct/FiniteFields/blob/dev-danielb/research/finite_learning/results/r63.csv).

## Where the savings come from

For the noiseless read-once trees in [[How to recover a product tree]],
R63 keeps R37's targeted sampling and [[Linear certificates for product trees]].
An accepted proposal ends the search. If discovery returns nothing or a check
fails, R63 passes the remaining random stream to R58 with all partners enabled.
R37 uses R33 at this point.

R58 stops comparing records at the first mismatch when possible. When a new
leaf needs a change of input to become visible, it tries changing one leaf,
then two, before rebuilding the active tree. [[Partial partner rows for product trees]]
explains how to stop testing a partner as soon as every move fails.
[[Wider partner search for product trees]] explains the choice of search limit.

For example, at 512 leaves with all paired attachments and seed 6306,
both methods spent 11,976 calls on discovery and found no proposal.
The remaining cost fell from 4,378,772 calls to 915,852. The complete
R63 run therefore cost 927,828 calls.

## Paired results

Each row sums six teachers from [[Paired attachments in product trees]],
seeds 6301 through 6306. The fraction specifies how many leaves after the
initial pair are assigned to paired attachments, rounded down to whole pairs.
Each learner starts at the teacher seed plus 10,000. The harness independently
counts probes and checks the recovered labelled tree and offsets up to child swaps.

| Leaves | Paired fraction | Fallbacks | R37 calls | R63 calls | Saved |
|---:|---:|---:|---:|---:|---:|
|128|0|0|6,285|6,285|0%|
|128|½|3|276,364|112,214|59.40%|
|128|1|6|616,799|188,125|69.50%|
|256|0|0|13,071|13,071|0%|
|256|½|6|3,343,289|1,153,364|65.50%|
|256|1|6|3,819,219|980,027|74.34%|
|512|0|0|27,666|27,666|0%|
|512|½|6|22,793,031|11,959,819|47.53%|
|512|1|6|23,978,810|5,945,232|75.21%|
|All| |33|54,874,534|20,385,803|62.85%|

The pooled percentage weights expensive runs heavily. At 512 leaves,
the half-paired group still costs about twice as much as the fully paired
group under R63. Both groups needed fallback every time. Fallback frequency
alone therefore misses an important difference in recovery cost.

Choose R63 when calls are expensive on these shapes. This experiment measured
calls only. Testing partner moves also costs local computation, and six seeds
per cell cannot establish that R63 always wins.
