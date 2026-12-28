# R33 · Exact learning with nonzero offsets

Run in research/finite_learning with the existing project (Julia 1.13.1).

```sh
julia --project=. test_r33.jl
julia --project=. bench_r33.jl > results/r33.csv
```

Use the R29 nonzero generator, both shapes, widths 32, 64, 128, 256,
512 and seeds 2901 through 2910 inclusive. Each learner starts its own
Xoshiro at teacher seed + 10000. Compare the default capped R29 learner
(including its checks) with uncapped R33. Both see only an evaluation
callback and width. Repeat each trial after warming, require identical
results and zero compilation time in the timed run. Seconds include the
allocating eval26 oracle and exclude teacher generation and comparison.
Treat single-run times as descriptive. Calls are the primary measure.

Exact means equality of the canonical dictionaries of labelled clades
and offsets. With all teacher offsets nonzero, every internal gate must
match. R33 pair_calls includes retargeting and final reconstruction.
Subtract n(n-1)/2 for retargeting alone. Other calls buy complete records,
including a fresh base at each stage. Empty fields do not apply to R29.

Enumerate unordered labelled binary trees and all nonzero offset tuples
for widths 2–4. Check one seeded run per teacher, comparing layout,
function and independently counted calls. Also sample 20 seeds per
shape at 4, 8, 32 and 64 inputs with a retarget coverage check per cell.
This exhausts small teachers, not random learner trajectories.
