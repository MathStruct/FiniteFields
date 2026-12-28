using Test
include("r40_experiment.jl")

@testset "selective retries" begin
    @test_throws ArgumentError learn40(identity,1,Xoshiro(1))
    successes = 0
    for n in (2,3,8,32,128), shape in (:random,:comb), seed in 3001:3010
        a = teacher29(Xoshiro(seed),n,shape;nonzero=true)
        calls = Ref(0)
        f = x->(calls[]+=1; eval26(a,x))
        r = learn40(f,n,Xoshiro(seed+10000))
        @test canonical26(r.tree)==canonical26(a)
        @test calls[]==r.calls==r.discovery+r.certificate+r.fallback
        @test 2(n+1)<=r.discovery<=r.bases*(n+1)<=24(n+1)
        @test 0<=r.repairs<=4
        if r.repairs==0 && r.local_success
            @test r.calls==learn39(x->eval26(a,x),n,Xoshiro(seed+10000),2).calls
        end
        successes += r.repairs>0 && r.local_success && r.fallback==0 && r.certificate==3n-2
    end
    @test successes>0
end

@testset "global retries after cap or clean audit" begin
    for (shape,n,seed,repairs) in ((:random,32,2903,4),(:comb,128,2901,3))
        a = teacher29(Xoshiro(seed),n,shape;nonzero=true)
        r = learn40(x->eval26(a,x),n,Xoshiro(seed+10000))
        @test !r.local_success && r.repairs==repairs
        @test r.fallback==0 && canonical26(a)==canonical26(r.tree)
    end
end
