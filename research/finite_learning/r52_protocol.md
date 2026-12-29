# R52 several second pivots

Replay results/r51.csv with caps 1, 4 and 16 in active order outside S.
Keep R51's first pivot and grid. Cache every mixed pair once per retarget.
Record attempts and first successes per rank, calls, pair probes, full
rebuilds and projected totals. Check canonical recovery and external counts,
and match cap one to R51. Compare paired calls across caps.
Run julia --project=. test_r52.jl and julia --project=. bench_r52.jl
(optional seed shards 4601:4610, sort by eighths,n,seed,cap).
Separately time the first three archived width 512 cases in serial after
one warmup, rotating cap order. Report elapsed seconds including oracle.
Run julia --project=. bench_r52.jl time with the shards finished.
The tries and hits fields in results/r52.csv list counts in rank order,
separated by colons. Total includes the same discovery cost as R51.
