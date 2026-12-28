# R48 deferred leaf pairs

Replay every results/r46.csv row with the same teacher and learner seeds.
Compare R46 to the same scan with one change. When a fitting pair of
leaves has zero informative rows across the current pool, remember the
first such pair and keep scanning. Use it only if no other fit exists.
Reset all pair decisions per proposal. Keep R46 budgets, certification
and exact fallback. Check both canonical trees against the teacher,
count actual oracle calls and require all control counts to match R46.

For each arm report the last proposal at the terminal budget. Mark
certified outcomes exact with step zero. On fallback classify the first
divergence using R47 (structure, offset, or a stalled correct prefix).
Compare fallback transitions, first errors, steps and total calls by
width. This is a retrospective comparison on the R47 development set.

Run julia --project=. test_r48.jl and julia --project=. bench_r48.jl
from research/finite_learning. An optional seed selects one shard.
Combine shards with one header in numeric eighths, width, seed order.
