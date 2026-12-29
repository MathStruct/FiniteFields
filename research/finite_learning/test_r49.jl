using Test
include("r49_experiment.jl")

@testset "Short-circuit record comparisons" begin
    @test_throws ArgumentError learn49(identity,1,Xoshiro(1))
    saves = retargets = 0
    for n in (2,3,4,8,16,32), k in (0,2,8), seed in 1:20
        a = teacher45(Xoshiro(seed),n,k)
        function run(learner)
            rng = Xoshiro(seed+10000)
            trace = Vector{GF16}[]
            r = learner(x->(push!(trace,copy(x)); eval26(a,x)),n,rng)
            @test r.calls==length(trace)
            @test canonical26(r.tree)==canonical26(a)
            (r,trace,rand(rng,UInt64))
        end
        b,t,u = run(learn33)
        r,s,v = run(learn49)
        @test (r.retargets,r.pair_calls,v)==(b.retargets,b.pair_calls,u)
        @test r.tree.edges==b.tree.edges && r.tree.offsets==b.tree.offsets
        @test r.calls<=b.calls
        saves += b.calls-r.calls
        retargets += r.retargets
        # A deferred suffix can move later in the transcript.
        counts = Dict{Vector{GF16},Int}()
        for x in t
            counts[x] = get(counts,x,0)+1
        end
        for x in s
            counts[x] = get(counts,x,0)-1
        end
        @test all(>=(0),values(counts))
    end
    @test saves>0 && retargets>0
end
