# R51 two-leaf retargeting

Replay the 82 rows of results/r50.csv with the same teacher and RNG
prefix. Preserve R50's first choice. If blocked, try the first active
leaf outside S as a second pivot. Search nonzero increments in nested
E24 order, first pivot outermost. Infer triples from the two mixed
rows. Reuse both rows on failure. Keep the final R33 reconstruction.

Check canonical recovery and external counts. Compare calls and wins,
ties and losses by width. Count second attempts, successes and full
rebuilds. Project the 300-case total with other costs fixed.

Run julia --project=. test_r51.jl and julia --project=. bench_r51.jl
in research/finite_learning. Optional seed shards 4601 through 4610
combine with one header sorted numerically by eighths, width and seed.
