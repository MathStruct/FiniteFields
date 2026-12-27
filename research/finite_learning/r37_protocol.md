# R37 · Targeted discovery

Run with Julia 1.13.1 in research/finite_learning.

```sh
julia --project=. test_r36.jl
julia --project=. test_r37.jl
julia --project=. bench_r37.jl > results/r37.csv
```

Pair with [R36](r36_protocol.md) by shape, n and seed. Use identical teachers,
24 random nonzero input columns and timing procedure. Count every oracle
invocation. Compare calls only. For each ten-seed cell take medians of total
calls and of bases × (n+1) − discovery, and count strict paired wins.
The latter difference measures unused singles at visited bases within R37.
It does not estimate savings over R36, which can visit different bases.

Start with three full columns. Scan pairs in R29 order using R27 elimination,
rejecting zero fitted internal offsets. Process at least three columns per
surviving pair. Stop once solved with at least e + number of unknown offsets
usable rows having a nonzero coefficient. At column 24 accept a consistent
solved fit even below target. Skip rows without representatives. On failure
to finish the tree or fit a common root offset across the initial bases,
restart from leaves with e increased from 3 through 8, caching all probes.
Send the first proposal directly to R36 verification. Omit R29 transcript
replay and random spot checks. Use R33 on exhaustion or certificate failure.
