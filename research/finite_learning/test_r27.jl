using Test
include("r27_experiment.jl")
@testset "R27" begin
    for n in (2,4,8,16,32,64,128), seed in 1:10
        rng = Xoshiro(seed)
        order,p = teacher26(rng,n)
        for offsets in (p,zeros(GF16,n-1),ones(GF16,n-1),rand(rng,E24[1:2],n-1))
            a = (order,offsets)
            calls = Ref(0)
            b,k = learn27(n,rng) do x
                calls[] += 1
                eval26(a,x)
            end
            @test calls[] == k == 24*(n+1)
            @test !isnothing(b) && canonical26(a)==canonical26(b)
            @test !isnothing(b) && all(1:10) do _
                x = rand(rng,E24,n)
                eval26(a,x)==eval26(b,x)
            end
        end
    end
    @test learn27(x->zero(GF16),8,Xoshiro(1))==(nothing,216)
    @test learn27(x->prod(x),4,Xoshiro(1);samples=1)==(nothing,5)
    @test_throws ArgumentError learn27(identity,6,Xoshiro(1))
    @test_throws ArgumentError learn27(identity,4,Xoshiro(1);samples=0)
end
