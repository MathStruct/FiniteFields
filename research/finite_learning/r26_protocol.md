# R26 · Chosen inputs for hidden balanced product trees

Run from research/finite_learning with Julia 1.13.1

```sh
julia --project=. --check-bounds=yes test_r26.jl
julia --project=. bench_r26.jl > results/r26.csv
```

For each width 8, 16, 32 and seed 2601 through 2700, Xoshiro draws a permutation
then independent uniform GF(16) offsets in bottom-up level order. Each internal
gate multiplies two children and adds its offset. The learner receives the
width and a noiseless evaluation oracle. Its separate Xoshiro seed adds 10000.
Each attempt samples independent nonzero coordinates, queries the base point
and every single +1 perturbation. Retry if any first difference vanishes.
Stop after 1024 attempts with abstention (the benchmark requires no abstentions).
Query every double perturbation once at the first successful point.

Count calls including retries, without caching. Report median elapsed seconds
over five warmed deterministic replays including oracle calls and RNG setup,
excluding teacher creation and scoring. Timings are local. Group CSV by n,
sum layout and function_ok, take median and maximum queries and median seconds.
The layout score compares every internal leaf set ignoring child order.
Function success requires identical root offset and identical nonzero offset
subtrees keyed by leaf set after contracting zero-offset products. This
suffices for equality by associativity and commutativity. It does not test
uniqueness. See the vault note “Finding product tree siblings with chosen inputs”.

## Local profile

At 32 inputs on seed 2601 the warmed call allocated 417,968 bytes.
Of 744 samples in learn26, 290 included the double probe on line 44
and 210 included decoding on line 48. Reproduce in this directory with
`julia --project=.` and the following code.

```julia
using Profile
include("r26_experiment.jl")
function sample26()
    tree = teacher26(Xoshiro(2601),32)
    oracle = x->eval26(tree,x)
    run() = learn26(oracle,32,Xoshiro(12601))
    run()
    @show @allocated run()
    Profile.clear()
    @profile for _ in 1:4000
        run()
    end
    Profile.print(format=:flat,sortedby=:count,mincount=20)
end
sample26()
```

## Additional review checks

The learner assumes an in-family noiseless oracle. Invalid or noisy oracles
can throw or yield an incorrect tree. The benchmark fails fast on any
abstention or mismatch, so function_ok is true on all completed rows.
The fixed single-probe batch simplifies accounting but spends calls after
a zero difference. A future benchmark could stop the batch early.

Run the following separately in Julia to check actual call counts, exact
layout with nonzero offsets and frequent ties with mixed zero offsets.

```julia
include("r26_experiment.jl")
for n in (8,16,32), seed in 1:1000, pool in (E24[1:2],E24[2:end])
    rng = Xoshiro(seed)
    a = (randperm(rng,n),rand(rng,pool,n-1))
    calls = Ref(0)
    b,k = learn26(x -> begin
        calls[] += 1
        eval26(a,x)
    end,n,rng)
    attempts,rem = divrem(k-binomial(n,2),n+1)
    @assert calls[]==k && rem==0 && 1<=attempts<=1024
    @assert canonical26(a)==canonical26(b)
    @assert any(iszero,a[2]) || canonical26(a,true)==canonical26(b,true)
end
```

The single R24 fixture in test_r26 has a zero factor. For independent
coverage of both branches, replay all R25 teachers on the Boolean cube.
Agreement there determines a multiaffine polynomial by interpolation
in one variable at a time. This also passed for all 100 seeds.

```julia
include("r26_experiment.jl")
for s in 2501:2600
    r = Xoshiro(s)
    t = trees25[rand(r,eachindex(trees25))]
    p = ntuple(_->rand(r,E24),7)
    b,k = learn26(x->tree24(products25(x,t),p),8,Xoshiro(s))
    @assert signature25((t,p)) == [
        eval26(b,[isodd(i>>j) ? one(GF16) : zero(GF16) for j in 0:7])
        for i in 0:255]
end
```
