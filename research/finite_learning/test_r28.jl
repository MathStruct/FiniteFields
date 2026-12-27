using Test
include("r28_experiment.jl")
@testset "Adaptive recovery" begin
    for n in (2,4,32,128,256,512), seed in 2801:2803
        a = teacher26(Xoshiro(seed),n)
        count = Ref(0)
        f = x->(count[]+=1; eval26(a,x))
        r = learn28(f,n,Xoshiro(seed+10000))
        @test r.calls == count[] == r.points*(n+1)+16r.checks
        @test canonical26(a)==canonical26(r.tree)
        @test r.checks>=1
    end
    a = teacher26(Xoshiro(86),4)
    oracle = x->eval26(a,x)
    b,_ = learn27(oracle,4,Xoshiro(10086);samples=2)
    @test canonical26(a)!=canonical26(b)
    r = learn28(oracle,4,Xoshiro(10086);limit=2)
    @test isnothing(r.tree) && r.rejected==1
    @test canonical26(learn28(oracle,4,Xoshiro(10086)).tree)==canonical26(a)
    @test learn28(x->zero(GF16),8,Xoshiro(1)).calls==216
    @test_throws ArgumentError learn28(identity,3,Xoshiro(1))
    @test_throws ArgumentError learn28(identity,4,Xoshiro(1);limit=1)
end
