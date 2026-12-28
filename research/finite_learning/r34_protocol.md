# R34 · Certified proposals

Run from research/finite_learning with Julia 1.13.1.

```sh
julia --project=. test_r34.jl
julia --project=. bench_r34.jl > results/r34.csv
```

Follow [R33](r33_protocol.md) for generation, seeds, timing and canonical
comparison. Pair with results/r33.csv by shape, n and seed. Compare discovery
with learn29 calls and total calls with learn33. Report medians by shape and
width. Count every oracle invocation, including repeated inputs. A missing
proposal costs zero certificate calls. A failed check stops on first mismatch.
Fallback continues the same RNG stream. Zero fallback calls means acceptance.
The tests count calls independently and inject proposals at finish34.
