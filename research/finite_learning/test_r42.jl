using Test
include("r42_experiment.jl")

@testset "R42 leaf evidence" begin
    for extra in 3:8, l in (false,true), r in (false,true)
        @test target42(l,r,extra,5)==(l && r && extra<5 ? 5 : extra)
    end
    for shape in (:random,:comb), n in (2,32,128), floor in 3:5
        a = teacher29(Xoshiro(2901),n,shape;nonzero=true)
        calls = Ref(0)
        f(x) = (calls[]+=1; eval26(a,x))
        r = learn42(f,n,Xoshiro(12901),floor)
        @test canonical26(r.tree)==canonical26(a)
        @test calls[]==r.calls
        if n==2
            @test r.discovery==3*floor
            @test r.retries==0
        elseif n==128 && shape==:random
            @test r.retries==1
        end
        @test 0<=r.retries<=5
        if floor==3
            @test r.calls==learn37(x->eval26(a,x),n,Xoshiro(12901)).calls
        end
    end
end
