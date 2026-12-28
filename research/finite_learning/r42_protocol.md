# R42 · Evidence for leaf pairs

From research/finite_learning run `julia --project=. test_r42.jl` and
`julia --project=. bench_r42.jl > results/r42.csv`. Replay each R37
teacher seed and discovery seed (teacher seed + 10000) from scratch
for each floor. Match floor 3 calls against results/r37.csv.

At global target t in 3 through 8, use max(t, floor) for pairs of
original leaves only. Keep R37's soft stopping rule, shared probe cache
within a run, root check, certification and fallback. Count every
proposal after the first as a retry, even if it uses only cached data.
Sum oracle calls including certificates and fallback. Compare within
(shape, n, seed) against floor 3. Check canonical equality on every run.

## Review

Claude Opus and Gemini Neon High reviewed the Julia experiment.
The target stays soft at exhaustion. Five retries alone cannot establish
success, so inspect fallback too. Added two-leaf probe counts and a seeded
retry regression after review. The baseline retry set matched all 58 R41
initial stalls and a second run reproduced the CSV byte for byte.
