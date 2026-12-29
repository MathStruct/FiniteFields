# R53 distinct labels first

Compare four partners against archived R52 caps four and sixteen on all
82 fallback cases. In active order outside S, take one partner per
distinct d_i*d_j/b_ij before any repeats. Fill remaining slots from
skipped partners in original order. Use only the first cached row.
Keep R52's grid and rebuild. Verify canonical teachers and external counts.
Report paired calls, wins/ties/losses and the fraction of the aggregate
gap from four to sixteen closed. Count how often the first four change.

Run julia --project=. test_r53.jl and julia --project=. bench_r53.jl
(optional seed shards 4601:4610 sorted by eighths, width, seed).
