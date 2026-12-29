# R63 paired end-to-end oracle calls

Freeze before running. For each fresh seed 6301 through 6306, cross widths
128, 256, 512 with R45 attachment eighths 0, 4, 8. Use original eval26.
Run R37 and R63 from separate Xoshiro(seed+10000) streams. Include every
teacher. Require canonical equality, independent oracle counts and identical
discovery and certificate counts and fallback decisions. Compare total calls
by width and shape, paired wins/ties/losses and pooled savings. No timing claim.
Run julia --project=. bench_r63.jl SEED per seed and concatenate in seed
order with one header. Run julia --project=. test_r63.jl separately.
