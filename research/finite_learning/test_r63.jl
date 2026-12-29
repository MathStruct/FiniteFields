using Test
include("bench_r63.jl")

@testset "R63" begin
    for n in (4,16,32), k in (0,4,8)
        r = pair63(n,k,6001)
        @test r.discovery > 0
        @test r.new > 0 || r.certificate == 3n-2
    end
    n = 16
    a = teacher45(Xoshiro(1),n,4)
    f = x -> eval26(a,x)
    direct = learn58(f,n,Xoshiro(3),n)
    for proposal in (nothing,teacher45(Xoshiro(2),n,4))
        r = finish34(f,n,Xoshiro(3),proposal,certify36,recover63)
        @test canonical26(r.tree) == canonical26(a)
        @test r.fallback == direct.calls
        @test iszero(r.certificate) == isnothing(proposal)
    end
    @test finish34(f,n,Xoshiro(3),a,certify36,(args...)->error("unexpected fallback")).fallback == 0
end

@testset "R63 forwards the advanced discovery stream to R58" begin
    a = teacher45(Xoshiro(6001),64,8)
    f = x -> eval26(a,x)
    rng = Xoshiro(16001)
    @test isnothing(discover37(f,64,rng).tree)
    expected = learn58(f,64,rng,64)
    @test learn58(f,64,Xoshiro(16001),64).calls != expected.calls
    r = pair63(64,8,6001)
    @test r.new == expected.calls > 0
    @test r.new != r.old
end
