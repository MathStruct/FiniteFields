using Test
include("r54_experiment.jl")

@testset "Wider partial rows agree with full rows" begin
    late = 0
    for n in (32,128,256), seed in 4601:4604, cap in (64,n)
        a = teacher45(Xoshiro(seed),n,8)
        f = x->eval26(a,x)
        b,r = map((learn52,learn54)) do learn
            rng = Xoshiro(seed+10000)
            rand(rng,E24[2:end],n,24)
            learn(f,n,rng,cap)
        end
        @test canonical26(a)==canonical26(b.tree)==canonical26(r.tree)
        @test (b.tries,b.hits,b.full,b.retargets)==(r.tries,r.hits,r.full,r.retargets)
        @test 0<=b.calls-r.calls==b.pair_calls-r.pair_calls
        late += sum(r.hits[65:end])
    end
    @test late>0
end
