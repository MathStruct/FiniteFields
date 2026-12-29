# R55 wider partner search

Run from research/finite_learning with Julia 1.13.1.

    julia --project=. test_r55.jl
    julia --project=. bench_r55.jl > results/r55.csv

Alternatively run one process per seed 4601 through 4610 with the seed
as the only argument. Keep one header and sort by numeric eighths, n,
seed, then policy (64 before all). Check each of the 82 distinct R54 keys
appears exactly once per policy and base equals the archived calls.

Recreate the R45 teacher and advance the learner RNG past discovery as in
R54. Keep the same first pivot, partner order and early rejection. Try up
to 64 partners or up to n (all eligible partners), restarting for each
policy. Count canonical matches and verify calls externally. Compare
fallback calls per teacher with R54 cap 16 and between policies. Report
attempts, early stops, full rebuilds and successful partner ranks grouped
as 1–16, 17–64 and 65+. The total column adds discovery for that case.

For the single-run timing check, run this from the same directory.
The small warmup absorbs compilation. Times include teacher evaluation.

```julia
include("r54_experiment.jl")
function trial(n,cap)
    a=teacher45(Xoshiro(4601),n,8)
    rng=Xoshiro(14601)
    rand(rng,E24[2:end],n,24)
    t=@timed learn54(x->eval26(a,x),n,rng,cap)
    @assert canonical26(t.value.tree)==canonical26(a)
    println((n,cap,t.value.calls,t.time,t.bytes))
end
trial(32,16)
for n in (128,256,512), cap in (16,64,n)
    GC.gc()
    trial(n,cap)
end
```
