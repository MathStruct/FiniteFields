using Test
include("r29_experiment.jl")
@testset "Unbalanced products" begin
    @test_throws ArgumentError learn29(identity,1,Xoshiro(1))
    for n in (2,3,7,17,64), shape in (:random,:comb), seed in 1:5
        a = teacher29(Xoshiro(seed),n,shape)
        count = Ref(0)
        f = x->(count[]+=1; eval26(a,x))
        r = learn29(f,n,Xoshiro(seed+10000))
        @test r.calls == count[] == r.points*(n+1)+16r.checks
        @test canonical26(a)==canonical26(r.tree)
        @test length(canonical26(r.tree,true))==n-1
        rng = Xoshiro(seed+20000)
        @test all(eval26(a,x)==eval26(r.tree,x) for x in (rand(rng,E24,n) for _ in 1:100))
    end
end
@testset "Offset controls" begin
    for shape in (:random,:comb)
        a = teacher29(Xoshiro(42),13,shape;nonzero=true)
        @test all(!iszero,a.offsets)
        b = learn29(x->eval26(a,x),13,Xoshiro(23)).tree
        @test canonical26(a,true)==canonical26(b,true)
        fill!(a.offsets,zero(GF16))
        b = learn29(x->eval26(a,x),13,Xoshiro(23)).tree
        @test canonical26(a)==canonical26(b)
    end
end
