# julia -t 8 --project=research/finite_learning research/finite_learning/r6_experiment.jl
using FiniteFieldArithmetic, Random, Statistics
using FiniteFieldArithmetic: bits, unsafe_frombits
include("GradedDistance.jl")
using .GradedDistance
include("ControlledDegree.jl")
include("FiniteLearning.jl")
include("SubfieldLattice.jl")
using .SubfieldLattice: random_over
include("RationalDecoding.jl")
using .RationalDecoding
include("EvolutionSearch.jl")
using .EvolutionSearch
include("R10.jl")

function run_grid()
    jobs = [(F,d,k,s) for F in (nim_field(12), GF2_16)
            for d in SubfieldLattice.divisors_of(degree(F))
            for k in (:mobius,:quadratic,:structured,:generic) for s in 1:10]
    domains = Dict(F => field_elements(F) for F in (nim_field(12), GF2_16))
    for (F,d,k,s) in jobs
        d == s == 1 && trial(F,d,k,0,domains[F],[2]; budget=16)
    end
    batches = Vector{Vector{NamedTuple}}(undef,length(jobs))
    Threads.@threads :dynamic for i in eachindex(jobs)
        F,d,k,s = jobs[i]
        batches[i] = trial(F,d,k,s,domains[F],2 .^ (1:8))
    end
    rows = reduce(vcat,batches)
    open(joinpath(@__DIR__,"results","r6_rates.csv"),"w") do io
        println(io,join(keys(first(rows)),","))
        for r in rows
            println(io,join(values(r),","))
        end
    end
    summarize(rows)
    return rows
end

function summarize(rows)
    groups = unique((r.n,r.d,r.kind,r.method) for r in rows)
    open(joinpath(@__DIR__,"results","r6_summary.md"),"w") do io
        write(io,read(joinpath(@__DIR__,"r6_protocol.md"),String))
        println(io,"\n## Exhaustive recovery at 256 samples\n")
        for kind in (:mobius,:quadratic,:structured,:generic)
            runs = filter(r -> r.m == 256 && r.kind == kind,rows)
            counts = String[]
            for method in unique(r.method for r in runs)
                batch = filter(r -> r.method == method,runs)
                push!(counts,"$method $(count(r -> r.exact,batch))/$(length(batch))")
            end
            println(io,"- **$kind** — ",join(counts,", "))
        end
        exceptions = filter(r -> r.m == 256 && r.method == :corrected && !r.exact, rows)
        hits = count(r -> r.sampled_inner_zero,exceptions)
        println(io,"\nTraining included the exceptional input in $hits of $(length(exceptions)) corrected failures.")
        println(io,"\n| n | d | target | learner | m50 | m90 | fit at 256 | exact at 256 | median μs at 256 |")
        println(io,"|---|---|---|---|---|---|---|---|---|")
        for group in groups
            batch = filter(r -> (r.n,r.d,r.kind,r.method) == group,rows)
            last = filter(r -> r.m == 256,batch)
            threshold(k) = minimum((m for m in 2 .^ (1:8) if
                count(r -> r.m == m && r.exact,batch) >= k); init=Inf)
            label(k) = isfinite(threshold(k)) ? string(Int(threshold(k))) : "—"
            us = round(median(r.seconds for r in last)*1e6; digits=1)
            cells = (group...,label(5),label(9),count(r -> r.fit,last),count(r -> r.exact,last),us)
            println(io,"| ",join(cells," | ")," |")
        end
    end
end
abspath(PROGRAM_FILE) == (@__FILE__) && run_grid()
