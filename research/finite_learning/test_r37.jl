using Test
include("r37_experiment.jl")

@testset "targeted proposals" begin
    @test_throws ArgumentError learn37(identity,1,Xoshiro(1))
    for n in (2,3,7,32,64,128), shape in (:random,:comb), seed in 3001:3010
        a = teacher29(Xoshiro(seed),n,shape;nonzero=true)
        calls = Ref(0)
        f = x->(calls[]+=1; eval26(a,x))
        r = learn37(f,n,Xoshiro(seed+10000))
        @test canonical26(r.tree)==canonical26(a)
        @test calls[]==r.calls==r.discovery+r.certificate+r.fallback
        @test r.discovery==3(n+1)+r.targeted
        @test 0<=r.targeted<=(r.bases-3)*(n+1)
        @test r.fallback==0 && r.certificate==3n-2
        if shape==:random && n==128
            @test 0<r.targeted<(r.bases-3)*(n+1)
        end
    end
end

@testset "representative selection" begin
    a,b = zero(GF16),one(GF16)
    l = (raw=[b,a,b],rep=fill(1,3),scale=ones(GF16,3))
    r = (raw=[a,a,b],rep=fill(2,3),scale=ones(GF16,3))
    g = merge37(l,r,a,a)
    @test g.rep[[1,3]]==[2,1]
    @test g.scale==[b,a,b]
end
