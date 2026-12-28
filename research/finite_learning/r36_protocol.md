# R36 · Linear verification

Run in research/finite_learning with Julia 1.13.1.

```sh
julia --project=. test_r34.jl
julia --project=. test_r36.jl
julia --project=. bench_r36.jl > results/r36.csv
```

Use the [R34 protocol](r34_protocol.md) unchanged except for the verifier.
Reject zero nonroot candidate offsets locally under the nonzero teacher
promise. Probe the base, singles, then R35 pairs in gate order. At each
gate check its child representatives first, then the extra pair for each
internal child in left-to-right order. Stop at the first mismatch.

Pair with results/r34.csv by shape, n and seed. Check equal discovery
counts, exact recovery, fallback counts and total calls per row. Within
each shape and width report medians across the ten seeds, computing
discovery/calls separately per row before taking its median. Archived
timings come from separate sessions. Compare query counts only.
