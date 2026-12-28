# R28 · Adaptive sampling with verification

Run from research/finite_learning with Julia 1.13.1.

```sh
julia --project=. --check-bounds=yes test_r27.jl
julia --project=. --check-bounds=yes test_r28.jl
julia --project=. bench_r28.jl > results/r28.csv
```

For each width 128, 256 and 512 use teacher26 with Xoshiro seeds
2801 through 2900. The noiseless balanced tree has shuffled leaves
and independent uniform GF(16) offsets at all multiplications.
Only the width and an evaluation oracle are given to the learner.
Reuse seed + 10000 for each schedule. Pre-draw nonzero coordinates
for all base points up to the cap. Query each point and its n single
+1 perturbations once. Rebuild R27 groups from cached observations
at every prefix from start through limit. Fixed schedules set both
to the same value. Adaptive uses 2 through 24.

Replay every observed value locally on each candidate until a mismatch.
For each survivor draw 16 independent full-field vectors from the
continuing RNG and query all 16. The verification vectors can differ
between schedules. Discard failed candidates and continue until success
or exhaustion. Cost is points × (n+1) + 16 × checks, where checks counts
whole verification batches. Rejected counts failed candidates at either
stage. No candidate failed verification in the main panel. The separate
seed 86 regression exercises rejection. For a fixed candidate with
uniform disagreement probability p, the independent check misses with
probability (1-p)^16. There is no assumed lower bound on p.

Score outside the learner via canonical26, comparing root and nonzero
offset clades for function recovery and all internal leaf sets for layout.
Abstentions have returned, function_ok and layout all false. Each row
times one warm repeat including oracle and verification, excluding
teacher generation and scoring. Timings are descriptive. Group by n and
start, sum Boolean columns and take medians over all seeds including
abstentions. The reported p95 is observation 95 in ascending order.

## Independent evaluation and profiling

All 30,000 additional evaluations and nested-prefix checks passed.
In one profile 597 of 2039 learn28 samples included matches28 and
670 included acquisition of perturbations. Counts are machine dependent.

```julia
include("r28_experiment.jl")
using Profile
function verify()
    for n in (128,256,512), seed in 2801:2900
        rng() = Xoshiro(seed+10000)
        x = rand(rng(),E24[2:end],n,24)
        @assert all(rand(rng(),E24[2:end],n,k)==x[:,1:k] for k in (8,12,16))
        a = teacher26(Xoshiro(seed),n)
        r = learn28(z->eval26(a,z),n,rng())
        q = Xoshiro(seed+20000)
        for _ in 1:100
            z = rand(q,E24,n)
            @assert eval26(a,z)==eval26(r.tree,z)
        end
    end
end
verify()
@profile verify()
Profile.print(format=:flat,sortedby=:count,mincount=100)
```

## Verification controls

Claude flagged that the regression counted rejections without distinguishing
the two stages. The following controls isolate them. The second oracle
deliberately changes its answers after acquisition. Verification inputs
are charged and discarded, never reused for fitting.

```julia
include("r28_experiment.jl")
a = teacher26(Xoshiro(86),4)
r = learn28(x->eval26(a,x),4,Xoshiro(10086);limit=2)
@assert (r.rejected,r.checks,r.calls)==(1,0,10)
count28 = Ref(0)
bad28(x) = prod(x) + ((count28[]+=1)>6 ? one(GF16) : zero(GF16))
r = learn28(bad28,2,Xoshiro(1);limit=2)
@assert isnothing(r.tree) && (r.rejected,r.checks,r.calls,count28[])==(1,1,22,22)
```

Gemini noted that a zero sibling can mask an error deeper in the tree.
The 16 queries give a fixed cost per check even after a mismatch.
Local replay evaluates a linear-size tree for every probe, so its
worst-case work per candidate is quadratic in width at fixed sample count.
