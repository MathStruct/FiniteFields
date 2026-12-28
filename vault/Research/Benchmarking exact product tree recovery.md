#algorithm #implementation #characteristic-2

> R33 implements [[Learning product trees with nonzero offsets]].
> Rebuilding restricted trees repeatedly accounts for much of the query
> cost at large widths.

> Julia: [learner](https://github.com/MathStruct/FiniteFields/blob/dev-danielb/research/finite_learning/r33_experiment.jl), [tests](https://github.com/MathStruct/FiniteFields/blob/dev-danielb/research/finite_learning/test_r33.jl), [protocol](https://github.com/MathStruct/FiniteFields/blob/dev-danielb/research/finite_learning/r33_protocol.md), [benchmark](https://github.com/MathStruct/FiniteFields/blob/dev-danielb/research/finite_learning/bench_r33.jl), [measurements](https://github.com/MathStruct/FiniteFields/blob/dev-danielb/research/finite_learning/results/r33.csv).

## Finding a changing step

Start from a uniform point over $\mathbb F_{16}$. R32 walks the prefixes
of an outside-coordinate replacement until the record changes. Instead,
keep two prefix lengths whose records respectively equal and differ from
the original. Test the midpoint and replace the endpoint with the same
classification. Even if the record changes back, adjacent final endpoints
give precisely the required step. The lower endpoint keeps all active
leaves live. Only the zero pattern of the change matters, so division by
the common nonzero increment is unnecessary.

With $k$ active leaves this takes at most $\lceil\log_2(n-k)\rceil$
midpoint records. Including the base and expected endpoint attempts,
the search costs $O(n^2\log n)$ expected calls across all stages.
Retargeting still costs $\binom{k}{2}$ further calls each time.
Reconstruction merges siblings inside the identified set first, preserving
its boundary even when a contracted offset vanishes. The final recovery
uses [[Certifying read-once product trees]] on all leaves.

## Paired measurements

The exhaustive suite covers $15+3\cdot15^2+15\cdot15^3=51{,}315$
teachers through four leaves, up to swapping children. Each gets one
seeded run. All recovered the labelled clades and offsets exactly.

The benchmark uses ten paired seeds per shape and width, all offsets
nonzero. R29 is the capped learner in [[Recovering unbalanced product trees]].
Entries are medians of oracle calls. Pair calls include the final
$\binom n2$ probes. The last column counts retargeting events.

| Shape | Inputs | R29 | R33 | R33 pair calls | Retargets |
|---|---:|---:|---:|---:|---:|
| random | 32 | 181 | 3,579 | 979 | 3 |
| comb | 32 | 115 | 3,541.5 | 983.5 | 4 |
| random | 64 | 471 | 18,501 | 6,123 | 6 |
| comb | 64 | 276 | 17,121.5 | 5,224 | 7.5 |
| random | 128 | 1,112.5 | 98,573.5 | 42,240 | 14.5 |
| comb | 128 | 661 | 95,871 | 40,501.5 | 15.5 |
| random | 256 | 2,971.5 | 593,154.5 | 339,153 | 29 |
| comb | 256 | 1,301 | 572,977.5 | 318,353.5 | 29 |
| random | 512 | 6,428.5 | 4,193,912.5 | 3,025,108.5 | 64 |
| comb | 512 | 3,094 | 3,760,814.5 | 2,603,786 | 60 |

Both learners recovered all 100 teachers. R29 used far fewer calls,
but its capped search has no comparable guarantee of returning a tree.
Doubling the width from 256 to 512 multiplied R33's median cost by
about 7.1 on random trees and 6.6 on combs. These finite samples do
not determine an asymptotic exponent.

At 512 inputs, subtract the final 130,816 pairs from each run's pair
count and divide by that run's total calls. The median share spent
on retargeting probes alone is 69% for random trees and 66% for combs.
A candidate next experiment is to check an R29 proposal with R30's
deterministic certificate and fall back to R33 if no proposal passes.
The nonzero-offset promise remains essential to that fallback.
