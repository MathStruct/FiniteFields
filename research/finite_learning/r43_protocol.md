# R43 — Can sparse derivatives predict savings?

Freeze before running. Select R42 floor five iff strictly more than half
of the 3n cached initial derivatives vanish. Otherwise use floor three.
Decide once per teacher without labels or new calls. A long comb can
lose many derivatives to a single zero subtree. Majority is a heuristic.

Pair both fixed floors and the selector on R42's 100 cases and separately
on fresh seeds 4301–4310, same shapes and widths, same seed + 10000 learner
stream. Primary endpoint is aggregate total calls versus floor three on
fresh cases. Report by shape, selection frequency, wins/ties/losses and
fallback. Require canonical equality throughout. Keep R37 unchanged.

## After the run

The initial comb rationale above was wrong. Nonzero leaf multipliers
preserve earlier differences. See [[Derivative sparsity in product trees]].
The correctness tests exercise 12 fresh cases without tuning the rule.
From research/finite_learning run `julia --project=. test_r43.jl` and
`julia --project=. bench_r43.jl > results/r43.csv`. Group by seed block
and shape, sum three, five and calls, and compare calls to three per row.
Both fixed totals per archived case matched results/r42.csv.

Claude Opus and Gemini Neon High found no selector defects in static
review. Added independent GF16 cache checks and coverage of both choices
after review. A second benchmark run reproduced the CSV byte for byte.
