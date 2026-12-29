# R64 paired learner timing

Repeat the entire R63 grid with original eval26. Warm both paths for both
learners, then run four pairs per teacher, R37 first on even seed + rep.
Time one learner including discovery, certificate, fallback and evaluation.
Exclude teacher, RNG and closure setup, explicit GC before each measurement,
and validation. Check canonical equality and replay R63 phase counts.
Report the median of four paired R63/R37 ratios per teacher, then median
and wins over teachers by width and shape. Report cumulative allocated
bytes (not peak memory), wall seconds, GC and compilation diagnostics.
Run one process per seed concurrently for seeds 6301 through 6306,
taskset -c CPU julia -t 1 --project=. bench_r64.jl SEED on CPUs 0 through 5.
Concatenate in seed order with one header into results/r64.csv.
Run julia --project=. test_r64.jl and python3 analyze_r64.py.
