# R29 · Unbalanced read-once product trees

Run from this directory with Julia 1.13.1.

```sh
for i in 27 28 29; do julia --project=. --check-bounds=yes test_r$i.jl; done
julia --project=. bench_r29.jl > results/r29.csv
```

Use Xoshiro seeds 2901 through 3000 per shape and width. Permute leaf IDs,
then either pop two random nodes without replacement or pop the last two,
appending their parent each time. Draw offsets only after building the edges.
Repeat with identical edges and nonzero offsets. The learner gets only width
and noiseless evaluation access. Start its Xoshiro at seed + 10000.

Use R28 prefixes of 2 through 24 nonzero base vectors, each with all single
+1 perturbations. Rebuild from scratch per prefix. Scan active pairs in index
order and restart after each merge. Use R27 with two fixed zeros at leaves,
one fixed zero for mixed pairs and rank two for two internal nodes. Missing
derivatives contribute no equation. If no pair fits or the root residual varies,
try the next prefix. Replay every probe locally before 16 fresh full-field queries.
Calls equal points times (width + 1) plus 16 per fresh batch.

Compare sorted descendant sets of internal gates, ignoring child order.
For function certification erase nonroot zero gates and compare offsets too.
This suffices by associativity and commutativity of multiplication. Verification
alone gives no guarantee. Four candidates failed replay, one each at seeds
2968, 2939, 2954 and 2976. Every run used one fresh batch and returned a
certified tree. See the vault note for medians. A second run reproduced all
columns except seconds. Time covers one warmed recovery including the oracle
and verification, excluding teacher generation and scoring.

## Exhaustive three-input control

All 1,048,576 comparisons passed for this ordering and learner seed.

```julia
include("r29_experiment.jl")
for u in E24, v in E24
    a = Tree29([(1,2),(4,3)],[u,v])
    b = learn29(x->eval26(a,x),3,Xoshiro(29)).tree
    for xyz in Iterators.product(E24,E24,E24)
        x,y,z = xyz
        @assert eval26(b,collect(xyz)) == (x*y+u)*z+v
    end
end
```

## Profile

In a separate session the pair test call in firstpair29 appeared in 345
of 453 panel samples. Scanning pairs from scratch can take cubic work in
width per prefix at fixed sample count.

```julia
using Profile
include("r29_experiment.jl")
function panel()
    for seed in 2901:3000
        a = teacher29(Xoshiro(seed),128,:random)
        learn29(x->eval26(a,x),128,Xoshiro(seed+10000))
    end
end
panel()
@profile panel()
Profile.print(format=:flat,sortedby=:count)
```

## Review notes

Claude highlighted masking of deep errors by zero leaves. The vault note
derives the miss probability for a bottom offset change. The CSV field
`rejected` counts failed candidates only. A prefix yielding no candidate
does not increment it. With start 2 and a successful return, the count of
such prefixes is points minus 2 minus rejected.

Claude also suggested stronger structural tests and explicit abstention
diagnostics. This additional check passed on the 600 nonzero controls and
600 all-zero variants. It checks every child ID exactly once and requires
children to precede parents. The smaller unit suite checks gate counts
and would report a method error on unexpected abstention.

```julia
include("r29_experiment.jl")
for n in (32,64,128), shape in (:random,:comb), seed in 2901:3000
    a = teacher29(Xoshiro(seed),n,shape;nonzero=true)
    @assert a.edges == teacher29(Xoshiro(seed),n,shape).edges
    for zeroed in (false,true)
        zeroed && fill!(a.offsets,zero(GF16))
        b = learn29(x->eval26(a,x),n,Xoshiro(seed+10000)).tree
        @assert !isnothing(b)
        @assert sort(vcat(first.(b.edges),last.(b.edges))) == collect(1:2n-2)
        @assert all(max(i,j)<n+k for (k,(i,j)) in enumerate(b.edges))
        @assert canonical26(a)==canonical26(b)
        @assert zeroed || canonical26(a,true)==canonical26(b,true)
    end
end
```

Gemini independently flagged masking and the greedy search order. Two
leaves with zero derivatives throughout a prefix pass the pair test
without evidence of siblinghood. Newest-first search can also accept a
false internal fit before finding a true pair. We retained this heuristic
and the R28 verification distribution for the reported experiment.
Each prefix supplies fresh mutable groups. Only the benchmark uses
structural tree equality via isequal, and scoring uses the gate maps.
