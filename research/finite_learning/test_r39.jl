using Test
include("r39_experiment.jl")

@testset "two dense columns" begin
    @test_throws ArgumentError learn39(identity,1,Xoshiro(1),2)
    @test_throws ArgumentError learn39(identity,2,Xoshiro(1),1)
    for n in (2,3,8,32,128), shape in (:random,:comb), seed in 3001:3010
        a = teacher29(Xoshiro(seed),n,shape;nonzero=true)
        for start in (3,2)
            calls = Ref(0)
            f = x->(calls[]+=1; eval26(a,x))
            r = learn39(f,n,Xoshiro(seed+10000),start)
            @test canonical26(r.tree)==canonical26(a)
            @test calls[]==r.calls==r.discovery+r.certificate+r.fallback
            @test 2(n+1)<=r.discovery<=r.bases*(n+1)
            @test 0<=r.skipped<=n
            if start==3
                @test r.calls+r.skipped==learn37(x->eval26(a,x),n,Xoshiro(seed+10000)).calls
            elseif n==2
                @test r.discovery==6 && r.skipped==2
            end
        end
    end
end
