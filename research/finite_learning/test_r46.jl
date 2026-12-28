using Test
include("r46_experiment.jl")
@testset "R46 growing sample budget" begin
    for (n,k) in ((2,0),(32,2),(128,4),(128,8))
        a = teacher45(Xoshiro(4601),n,k)
        calls = Ref(0)
        f = x->(calls[]+=1; eval26(a,x))
        r = learn46(f,n,Xoshiro(14601))
        @test canonical26(r.tree)==canonical26(a)
        @test calls[]==r.calls==r.discovery+r.certificate+r.fallback
        b = learn44(x->eval26(a,x),n,Xoshiro(14601))
        @test (r.columns==24)==iszero(b.fallback)
        @test r.columns>24 || r.calls==b.calls
        if n==128
            @test r.columns==(k==4 ? 48 : 96)
            @test iszero(r.fallback)==(k==4)
        end
    end
    calls = Ref(0)
    f = x->(calls[]+=1; prod(x))
    p = discover37(f,4,Xoshiro(1))
    q = discover37(f,4,Xoshiro(2);previous=p)
    @test q.x[:,1:24]==p.x
    @test q.discovery==p.discovery==calls[]
    @test q.seen[:,1:24]==p.seen
end
