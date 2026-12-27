# R18 · Backward costs on the R16 circuits

Use the [R16 environment](r16_protocol.md) at parent d2f97f9 plus this change.
From research/finite_learning run

```sh
julia --project=. test_r18.jl
julia --project=. bench_r18.jl > results/r18_raw.csv
```

The benchmark also replaces results/r18_steps.csv. Use only training rows
from the ten paired seeds and both teacher and control splits. Skip the
linear control because it has no biased product gates. Seed zero warms
each specialization and is excluded from both files.

## One sweep

For each row cache child outputs l,r and prediction z. Tabulate the root
mismatch at z+h for every change h. Pull that table back through the
product by looking up hr and lh with the other child fixed. Adding a bias
passes its change through unchanged. Sum costs in Int across rows, storing
zero once. Stream the three tables and rebuild at each new base.

For shared or rejoining paths, tabulate the joint cost at change
(l+v)(r+w)−lr. Read (h,h) for a shared bias or (hc,hd) for a copied
gate feeding multipliers c,d. Two wires cover all affected paths here.
The independent estimate adds the two axis costs and subtracts the
unchanged cost once. This signed estimate can be negative. Compare its
first minimum against fresh enumeration at every exact base, including
terminal sweeps. Record actual loss for that proposal even if it increases
loss. These are paired one-step comparisons, not independent trajectories.

In the steps file indices start at one for staying put, then follow R17
coordinate and nonzero encoding order. Absolute error sums over entries.
The pair label on trees means exact single-wire tables. All 7,507 exact
scores across 323 sweeps matched enumeration, so the first minima agree.
All timed fits also matched R17 final parameters and loss.

| circuit | q | independent agrees | increases | absolute error / entries | extra errors over optimal moves |
|---|---:|---:|---:|---:|---:|
| shared | 2 | 19/23 | 2 | 46/69 | 12 |
| shared | 4 | 18/29 | 6 | 1129/203 | 216 |
| shared | 16 | 22/43 | 7 | 175243/1333 | 93580 |
| rejoin | 2 | 25/31 | 0 | 42/155 | 8 |
| rejoin | 4 | 36/45 | 3 | 1297/585 | 57 |
| rejoin | 16 | 28/44 | 4 | 125485/2684 | 2601 |

## Cost to reach the same training loss

Use one initial pass and at most 255 further candidate passes in complete
neighborhoods. Stop at zero or no improvement. Direct R17 and cached
search can stop at the first perfect candidate. Tables finish the sweep.
Only R17 has the ten-second guard. No fit approached it. Cached tree search
stores (l,r,z,y) per row and scores changes directly using the same product
identities. Other circuits also cache c,d to handle coupled changes.
Timings include initial loss and rebuilding caches each sweep,
exclude data generation and oracle checks, and use one warmed observation
per fit in fixed method order. E is supplied to table and cached fits,
while R17 constructs it internally. Treat tiny timings as indicative only.

Median microseconds over 20 fits per cell, including controls

| circuit | q | direct | exact tables | cached coordinate |
|---|---:|---:|---:|---:|
| tree | 2 | 0.93 | 0.50 | 0.30 |
| tree | 4 | 10.96 | 5.21 | 1.83 |
| tree | 16 | 11264.82 | 2477.03 | 943.20 |
| shared | 2 | 0.71 | 0.43 | 0.22 |
| shared | 4 | 7.52 | 12.07 | 1.76 |
| shared | 16 | 8280.23 | 19720.08 | 900.64 |
| rejoin | 2 | 1.08 | 0.75 | 0.37 |
| rejoin | 4 | 15.37 | 14.43 | 3.10 |
| rejoin | 16 | 16998.46 | 21300.07 | 2063.63 |

Raw allocated bytes are cumulative Julia allocations per fit. In the steps
file, payload_bytes sums sizeof over the score vector and either the live
tables or the row cache for a full sweep. This excludes array headers,
spare capacity and inputs. Table payload on this 64-bit host is 8 times
(3q + entries) bytes, plus 8q² for joint costs.

| q=16 circuit | independent | exact tables | cached coordinate |
|---|---:|---:|---:|
| tree | — | 752 | 131440 |
| shared | 632 | 2680 | 196856 |
| rejoin | 872 | 2920 | 197096 |

Prefer cached coordinate search on these three circuits when memory permits.
At q=16 both joint tables lose to direct evaluation and fill
256 cells per row for 15 nonzero candidate queries. Independent proposals
increase loss in 22 of 215 sweeps. Neither finding establishes behavior
on larger circuits.

## Review follow-up

Added cached comparisons for both coupled circuits, measured live payload
separately from allocations and checked independent predictions and early
stopping in tests. Retained signed estimates only for the approximation.
Exact R15 totals remain nonnegative. Independent proposals have no matched
loss trajectory, so only exact fits enter the timing comparison.
