# R45 — Intermediate product trees

Frozen before measurement. Start with two leaves. Of the remaining n−2
leaves put 2 floor((n−2) k / 16) in disjoint pairs, for k in 0,1,2,4,6,8.
Shuffle the single and paired attachments uniformly along the spine.
Use random leaf labels and independent uniform nonzero GF16 offsets.
The endpoints are a comb and a spine fed entirely by pairs at even widths.

Pair R44 unchanged against fixed floors three and five at widths
32,64,128,256,512 with seeds 4601–4610 per setting, learner seed +10000.
Primary endpoint is total calls versus three pooled over k=1,2,4,6.
Report both controls separately, selections, wins/ties/losses, fallbacks
and canonical equality. Treat reused seeds as descriptive comparisons.

## Reproduction

From research/finite_learning run `julia --project=. test_r44.jl`,
`julia --project=. test_r45.jl` and
`julia --project=. bench_r45.jl > results/r45.csv`.
Require 300 unique (eighths,n,seed) triples and exact=true throughout.
Group by eighths, sum three, five, calls and fallback, count selected=5
and compare calls with three row by row. The last four diagnostics
(retries, certificate, fallback, exact) describe the selector except
that exact checks all three arms. For each width and seed, all k share
the initial leaf permutation and learner seed. The rows are dependent.

Claude Opus and Gemini Neon High found no blocking defects in static review.
The measured run split the loop by seed across ten processes, then sorted
by numeric eighths, width and seed. All 300 rows passed. Two stopped serial
runs matched the first 99 rows byte for byte. No full serial replay.
