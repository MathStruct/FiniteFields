# R50 one-row retargeting

Use all 82 archived R49 rows, preserving the teacher, initial random
stream and R49 comparisons. For a derivative-only change choose the
first affected leaf in active order. Query its mixed derivatives with
every other active leaf. Try the first admissible nonzero increment in
E24 order. If none exists, reuse the row for full R33 reconstruction.
Keep the final all-pairs reconstruction.

Compare actual oracle calls against results/r49.csv, including the final
reconstruction in both pair counts. Check canonical recovery and external
call counts. Report wins, ties, losses, full retarget reconstructions and
total calls by width. The changed point can change later decisions.
Project the 300-case total with R46 nonfallback costs fixed.

Run julia --project=. test_r50.jl and julia --project=. bench_r50.jl
in research/finite_learning. For parallel replay pass one seed per run
(4601 through 4610), keeping one header and sorting numerically by
eighths, width and seed.
