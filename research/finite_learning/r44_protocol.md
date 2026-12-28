# R44 — Do mostly nonzero derivatives predict savings?

Frozen before running. Choose leaf floor five once if at most 10% of the
3n cached differences vanish, three otherwise. The cutoff allows some
variation around the comb heuristic of one zero in fifteen. No shape input.
Pair against both fixed floors on fresh seeds 4401–4410, random and comb,
widths 32,64,128,256,512, learner seed +10000. Primary endpoint is total
calls against three across all 100 fresh cases. Require canonical equality
and report selections, wins/ties/losses and fallbacks by shape. Replay both
R43 blocks separately for context. Leave R37 unchanged.

## Reproduction

From research/finite_learning run `julia --project=. test_r43.jl`,
`julia --project=. test_r44.jl` and
`julia --project=. bench_r44.jl > results/r44.csv`. Require 300 complete
rows. Group by seed range and shape, count selected=5, sum three, five,
calls and fallback, and compare calls with three on each row.
Both fixed call counts matched R43 on all 200 replayed cases.

Claude Opus and Gemini Neon High found no blocking defects in static review.
Checked both test suites, per-block aggregates and byte-identical replay.
