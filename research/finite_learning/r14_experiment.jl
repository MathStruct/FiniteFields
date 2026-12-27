using Random, FiniteFieldArithmetic, Printf
include("FiniteLearning.jl")
include("SubfieldLattice.jl")
using .FiniteLearning, .SubfieldLattice
include("ArtinSchreierRelation.jl")

const METHODS = (:relation_fixed,:relation_srm,:relation_srm_loose,:directed_r1,
                 :directed_r2,:directed_r4,:single_root)
const DRAWS = 4096

function observations(rng,truth,X,regime)
    regime in (:uniform,:single_first,:single_random) || throw(ArgumentError("unknown regime"))
    if regime == :uniform
        return shuffle!(rng,[(x,y) for x in X for y in truth[x]])
    end
    support = shuffle!(rng,[x for x in X if !isempty(truth[x])])
    [(x,regime == :single_first ? first(truth[x]) : rand(rng,truth[x])) for x in support]
end

function learn(xs,ys,F,method)
    r = findfirst(==(method),(:directed_r1,:directed_r2,:directed_r4))
    isnothing(r) && return learn_relation(xs,ys,F,method)
    V = features(reshape(xs,:,1),monomials(1,(1,2,4)[r]))
    d,a = srm(V,ys,divisors_of(degree(F)); unique=true)
    a,d
end

function score(model,truth,X,method)
    if model isa ASRelation
        pred = oracle(model,X)
    else
        V = features(reshape(X,:,1),monomials(1,length(model)-1))
        pred = Dict(x=>[y] for (x,y) in zip(X,V*model))
    end
    exact_relation = pred == truth
    if method == :single_root
        for roots in values(pred)
            isempty(roots) || resize!(roots,1)
        end
    end
    hits = sum(count(in(pred[x]),truth[x]) for x in X)
    (;pred,exact_relation,forward_exact=pred==truth,branch_recall=hits/length(X))
end

# Absolute first-root share deviation for observed inputs, with sample size.
function worst_branch(freq)
    maximum((abs(a/(a+b)-0.5),a+b) for (a,b) in Iterators.partition(freq,2) if a+b>0)
end

function diagnostics(model,truth,X,seed)
    counts = generate(Xoshiro(seed),model,X,DRAWS)
    pairs = [(x,y) for x in X for y in truth[x]]
    freq = [get(counts,p,0) for p in pairs]
    tv = (sum(abs.(freq ./ DRAWS .- 1/length(X))) + 1-sum(freq)/DRAWS)/2
    hits = count(!iszero,freq)
    (;recall=hits/length(X),precision=hits/length(counts),tv,freq)
end

function trial!(rows,samples,F,d,i)
    n = degree(F)
    seed = 1400000+10000n+100d+i
    rng = Xoshiro(seed)
    X = collect(elements(F))
    R = target(rng,F,d)
    truth = oracle(R,X)
    cache = Dict()
    for regime in (:uniform,:single_first,:single_random)
        pool = observations(rng,truth,X,regime)
        for m in (1,2,4,8,16,32)
            m > length(pool) && break
            data = pool[1:m]
            xs,ys = first.(data),last.(data)
            primary = (nothing,0)
            for method in METHODS
                if method == :single_root
                    model,h = primary
                    seconds = 0.0
                else
                    learn(xs,ys,F,method) # warm this path
                    seconds = @elapsed model,h = learn(xs,ys,F,method)
                    method == :relation_srm && (primary = (model,h))
                end
                abstain = isnothing(model)
                relation = model isa ASRelation
                s = abstain ? nothing : score(model,truth,X,method)
                fit = !abstain && all(y in s.pred[x] for (x,y) in data)
                inverse = relation && all(inverse_image(model,y)==inverse_image(R,y) for y in X)
                sample = if relation && method != :single_root
                    get!(cache,model) do
                        stats = diagnostics(model,truth,X,seed+500000)
                        id = length(samples)+1
                        push!(samples,(;id,seed,exact=model==R,stats...))
                        id
                    end
                else
                    0
                end
                push!(rows,(;n,d,i,seed,regime,m,method,rank=min(2,length(unique(xs))),
                    d_true=true_degree(R),returned_d=h,abstain,fit,coefficient_exact=model==R,
                    exact_relation=!abstain && s.exact_relation,
                    forward_exact=!abstain && s.forward_exact,inverse_exact=inverse,
                    branch_recall=abstain ? 0.0 : s.branch_recall,seconds,sample))
            end
        end
    end
end

function csv(path,rows)
    open(path,"w") do io
        println(io,join(keys(first(rows)),","))
        for row in rows
            println(io,join((v isa Vector ? join(v,"|") : v for v in values(row)),","))
        end
    end
end

avg(f,g) = sum(f,g)/length(g)
function thresholds(g,key)
    grid = sort(unique(r.m for r in g))
    rates = [avg(r->getproperty(r,key),filter(r->r.m==m,g)) for m in grid]
    join((something(findfirst(>=(p),rates),0) == 0 ? "–" :
          string(grid[findfirst(>=(p),rates)]) for p in (0.5,0.9)),"/")
end

degree_match(r) = !r.abstain && r.returned_d == r.d_true

function report(io,rows,samples)
    println(io,"""# R14 • Implicit relation learning

Ten seeded targets per divisor of each degree, shared nested prefixes. Each threshold
pair gives the first measured m reaching 50% / 90% within a field and regime,
pooled over sampled degrees. A dash means never reached. Recall uses mean branch
recall. Abstentions score zero. Counts and mean learner times cover all prefixes.
The single-root row reuses SRM coefficients and inverse, with zero extra training time.
Its fit and forward scores reflect the truncated answers. Directed graphs have no
inverse model. Rank is the rank of the two-column relation system.

n | regime | method | trials | abstained | fit | exact | forward | inverse | exact m | forward m | recall m | mean μs
---|---|---|---|---|---|---|---|---|---|---|---|---""")
    for key in unique((r.n,r.regime,r.method) for r in rows)
        g = filter(r->(r.n,r.regime,r.method)==key,rows)
        println(io,join((key...,length(g),count(r->r.abstain,g),count(r->r.fit,g),
            count(r->r.exact_relation,g),count(r->r.forward_exact,g),count(r->r.inverse_exact,g),
            thresholds(g,:exact_relation),thresholds(g,:forward_exact),thresholds(g,:branch_recall),
            round(avg(r->r.seconds,g)*1e6;digits=2))," | "))
    end
    println(io,"\n## Two observations\n")
    for regime in (:uniform,:single_first,:single_random), method in METHODS[1:3]
        g = filter(r->r.regime==regime && r.method==method && r.m==2,rows)
        full = filter(r->r.rank==2,g)
        println(io,"- $regime $method recovered $(count(r->r.exact_relation,g))/$(length(g)) relations, ",
            "$(count(r->r.exact_relation,full))/$(length(full)) at full rank. ",
            "Returned degree matched the minimal degree in $(count(degree_match,g))/$(length(g)).")
    end
    println(io,"\n## Monte Carlo diagnostics\n")
    for exact in (true,false)
        g = filter(s->s.exact==exact,samples)
        isempty(g) && continue
        if exact
            gap,k = maximum(worst_branch(s.freq) for s in g)
            println(io,"- Largest per-input first-root share deviation from half among exact models was $(round(gap,digits=4)) over $k draws at that input.")
        end
        firsts = sum(s->sum(s.freq[1:2:end]),g)
        total = sum(s->sum(s.freq),g)
        @printf(io,"- Exact model = %s. Full coverage %d/%d. Mean support recall %.4f, precision %.4f, empirical TV %.4f. First root among on-target draws %d/%d.\n",
            string(exact),count(s->s.recall==1,g),length(g),avg(s->s.recall,g),
            avg(s->s.precision,g),avg(s->s.tv,g),firsts,total)
    end
    println(io,"""

Each distinct valid learned relation per target gets $DRAWS draws using target seed
plus 500000. Join sample to id in r14_samples.csv (0 means no sampler).
Frequency counts follow the target's supported inputs in field enumeration order,
two roots each in enumeration order. The remaining draws are off target.
These measurements concern only the normalized noiseless model.""")
end

function main()
    rows,samples = NamedTuple[],NamedTuple[]
    for F in (nim_field(4),nim_field(6),GF256), d in divisors_of(degree(F)), i in 1:10
        trial!(rows,samples,F,d,i)
    end
    path = joinpath(@__DIR__,"results","r14_")
    mkpath(dirname(path))
    csv(path*"rates.csv",rows)
    csv(path*"samples.csv",samples)
    open(io->report(io,rows,samples),path*"summary.md","w")
end

abspath(PROGRAM_FILE)== (@__FILE__) && main()
