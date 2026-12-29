#comparison #characteristic-2

> R58 gives the move filter a fixed copy of the mixed derivative.
> All 24 teachers took less time and allocated fewer bytes than in R57.

> Julia: [filter](https://github.com/MathStruct/FiniteFields/blob/dev-danielb/research/finite_learning/r54_experiment.jl), [experiment](https://github.com/MathStruct/FiniteFields/blob/dev-danielb/research/finite_learning/r58_experiment.jl), [tests](https://github.com/MathStruct/FiniteFields/blob/dev-danielb/research/finite_learning/test_r58.jl), [protocol](https://github.com/MathStruct/FiniteFields/blob/dev-danielb/research/finite_learning/r58_protocol.md), [benchmark](https://github.com/MathStruct/FiniteFields/blob/dev-danielb/research/finite_learning/bench_r58.jl), [measurements](https://github.com/MathStruct/FiniteFields/blob/dev-danielb/research/finite_learning/results/r58.csv).
> Julia: [allocation profile](https://github.com/MathStruct/FiniteFields/blob/dev-danielb/research/finite_learning/profile_r58.jl).

## Why the filter can use a copy

In [[Partial partner rows for product trees]], each partner and leaf
determine a mixed derivative `b`. A cache miss overwrites the initial
lookup with a probe result. By the time the filter runs, this value is
fixed for every candidate move. The predicate runs synchronously and
never writes to `b`, so `let value = b` preserves both the surviving
moves and their order. The shared buffer from [[Reusing candidate buffers for product trees]]
and all probe decisions stay the same.

With the protocol's stand-in oracle on Julia 1.13.1, six optimized statements
mentioned `Core.Box` in the original specialization and zero in R58.

## Paired recovery

Each row summarizes 12 teachers from [[Timing wider partner searches for product trees]].
For each teacher divide the median of three R58 runs by the median of
three fresh R57 runs, then take the median ratio across teachers.

| Leaves | Time change | Allocated bytes change | Faster teachers |
|---:|---:|---:|---:|
| 256 | −59.17% | −60.93% | 12/12 |
| 512 | −48.20% | −50.07% | 12/12 |

All 144 runs recovered the canonical tree and matched R56 calls and
rebuilds. Attempts and hits by rank and early stops agreed within each
teacher. The R57 measurements reproduced archived R57 allocated bytes
exactly. Recorded compilation time was zero. Processes shared the host.
Seed parity balanced order overall, but each teacher kept the same
order for all three repetitions. These timings cover direct fallback
including teacher evaluation. R37 remains the default.

At 256 leaves on seed 5601 with half paired attachments, the largest
sampled sites were vector growth and copying in
[`eval26`](https://github.com/MathStruct/FiniteFields/blob/dev-danielb/research/finite_learning/r29_experiment.jl#L23-L29)
(37,840 and 17,808 sampled bytes at rate 0.0002). A follow-up could
measure a private preallocated evaluation vector per teacher, reporting
the effect on benchmark overhead separately from learner changes.
