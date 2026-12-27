# R20 · Probabilistic inference on the R16 tree

Run from this directory with Julia 1.13.1. Use the R16 environment and a clean
Lenticulum.jl checkout at 9b5ab701538aac874376d5ae7f54cb13f961d1d7 with its
lib/Mycelium.jl environment instantiated for the optional test.

```sh
julia --project=. --check-bounds=yes test_r20.jl
LENTICULUM_ROOT=/path/to/Lenticulum.jl julia --project=. --check-bounds=yes test_r20_lenticulum.jl
julia --project=. bench_r20.jl > results/r20.csv
```

## Model and checks

Draw three independent uniform biases u,v,w once per model. The same tuple
governs every example. For inputs a,b,c,d, the output is (ab+u)(cd+v)+w.
Addition and multiplication factors put mass one on their single output.
Compose these lookup tables to eliminate internal wires, leaving one likelihood
table per example indexed by u,v,w. Given output z, assign label z probability
1−ε and each other label ε/(q−1). Use ε=0.1 for fitting and posterior prediction.
R16's actual data remain noiseless teachers or independent labels, so this
noise assumption is deliberately misspecified. The uniform prior cancels in
normalization. Enumeration uses R16 predict directly and sums log likelihoods.

A single table with three bias leaves forms a tree. Test every table entry,
marginal, joint and held-out forecast against enumeration, including ε=0 and 1.
Exact inference rejects contradictory noiseless observations. For ε=0 or 1 intersect the
supports of all tables before BP, reject empty intersections and restrict
the final joint to that support. Frozen marginal modes use the unprojected
variable messages and need not form a supported tuple. The optional adapter replaces the local sum-product
update with Mycelium.TableFactor and factor_message, using positional
LenticulumCore.CategoricalBelief inputs in elements order. Check one and four
examples in each field. Timings use the standalone code.

## Cycles and scoring

With multiple examples, initialize uniform messages. Each synchronous round
multiplies incoming messages except the recipient in log space, then contracts
each table against the other two cavities. Stop when maximum absolute undamped
message change is ≤1e−9 or after 100 residual checks. Otherwise mix old and new
messages equally. Keep the last assessed iterate even on failure. The CSV logs
the terminal residual, check count and convergence for both views of each fit.

For prediction, average normalized local joint beliefs, then integrate the
label channel over this approximate joint. This heuristic preserves local
correlations but has no guarantee on cycles. Separately freeze each weight at
its first marginal mode. Score frozen models and R17 coordinate and R18 cached
search through the same ε=0.1 channel. Both searches use their existing 256-pass
budgets. All methods use the same R16 splits and seeds 1–10. No validation tuning.
Use first maximum for ties, summed multiclass Brier loss per example and
top-label expected calibration error with ten equal-width right-closed bins.
Small tests (4 or 64 cases) make calibration estimates noisy.

## Results

Means over ten seeds include failures. Fit times and cumulative allocated bytes
are medians of one warmed fit per seed, excluding prediction. Allocation measures
traffic, not peak memory. Paired frozen rows repeat the fit cost. The BP column
counts converged fits out of ten. See [per-seed data](results/r20.csv).

| q | control | method | accuracy | Brier | ECE | μs | bytes | BP |
|---|---|---|---|---|---|---|---|---|
| 2 | false | bp | 0.875 | 0.08459 | 0.1545 | 326.2 | 8.517e+05 | 10 |
| 2 | false | bp_fixed | 0.875 | 0.22 | 0.185 | 326.2 | 8.517e+05 | 10 |
| 2 | false | exact | 0.9 | 0.0855 | 0.1354 | 1.232 | 976 | — |
| 2 | false | exact_fixed | 0.875 | 0.22 | 0.185 | 1.232 | 976 | — |
| 2 | false | r17_fixed | 0.85 | 0.26 | 0.17 | 0.842 | 560 | — |
| 2 | false | r18_fixed | 0.85 | 0.26 | 0.17 | 0.225 | 256 | — |
| 2 | true | bp | 0.3 | 0.7318 | 0.3952 | 875.8 | 2.35e+06 | 2 |
| 2 | true | bp_fixed | 0.45 | 0.9 | 0.45 | 875.8 | 2.35e+06 | 2 |
| 2 | true | exact | 0.35 | 0.8943 | 0.4938 | 1.303 | 976 | — |
| 2 | true | exact_fixed | 0.35 | 1.06 | 0.55 | 1.303 | 976 | — |
| 2 | true | r17_fixed | 0.425 | 0.94 | 0.475 | 0.957 | 560 | — |
| 2 | true | r18_fixed | 0.425 | 0.94 | 0.475 | 0.261 | 480 | — |
| 4 | false | bp | 1 | 0.01333 | 0.1 | 7425 | 1.463e+07 | 10 |
| 4 | false | bp_fixed | 1 | 0.01333 | 0.1 | 7425 | 1.463e+07 | 10 |
| 4 | false | exact | 1 | 0.01333 | 0.1 | 77.63 | 2416 | — |
| 4 | false | exact_fixed | 1 | 0.01333 | 0.1 | 77.63 | 2416 | — |
| 4 | false | r17_fixed | 0.7656 | 0.4196 | 0.2544 | 7.489 | 560 | — |
| 4 | false | r18_fixed | 0.7656 | 0.4196 | 0.2544 | 1.728 | 1248 | — |
| 4 | true | bp | 0.2562 | 1.302 | 0.6436 | 1.089e+04 | 1.963e+07 | 9 |
| 4 | true | bp_fixed | 0.2562 | 1.303 | 0.6437 | 1.089e+04 | 1.963e+07 | 9 |
| 4 | true | exact | 0.2672 | 1.248 | 0.6101 | 77.45 | 2416 | — |
| 4 | true | exact_fixed | 0.2672 | 1.284 | 0.6328 | 77.45 | 2416 | — |
| 4 | true | r17_fixed | 0.2391 | 1.332 | 0.6609 | 10.35 | 560 | — |
| 4 | true | r18_fixed | 0.2391 | 1.332 | 0.6609 | 1.763 | 1760 | — |

The CSV also records total variation between the averaged BP joint and the
enumerated posterior. Mean distances on GF(2) and GF(4) are 0.0383 and below
1e−90 on teachers, but 0.462 and 0.417 on controls. Convergence alone does
not establish accuracy.

Both posterior predictors recovered every held-out GF(4) teacher label. Cached
search was cheapest but averaged 76.56% accuracy there. Enumeration covers
only 8 or 64 tuples here and beats BP on fit time in every group. BP missed
the tolerance on nine independent-label trials. These results concern only
the tiny tree circuit. Each collapsed table already costs q³ entries.
