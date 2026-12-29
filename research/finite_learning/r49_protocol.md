# R49 short-circuit comparisons

Use the 82 rows with positive fallback in results/r46.csv. Reconstruct
each teacher with teacher45 and advance the learner stream past the
initial 24 nonzero columns. Later columns use a separate stream.
Run R33 and R49 from copies of this state. Require exact canonical
recovery, the archived R33 count, equal retarget and pair counts,
equal next random word and no increase in calls. Report paired totals
by width. Add archived discovery and certificate costs for projections
across the original 300 cases. This measures oracle queries only.

From research/finite_learning run julia --project=. test_r49.jl and
julia --project=. bench_r49.jl. An optional seed selects one shard.
Combine seeds 4601 through 4610 with one header in numeric order by
eighths, width and seed.
