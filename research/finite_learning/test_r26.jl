using Test
include("r26_experiment.jl")
@testset "R26" begin
    for n in (2,4,8,16,32), seed in 1:10
        rng = Xoshiro(seed)
        t = teacher26(rng,n)
        for p in (t[2],zeros(GF16,n-1),ones(GF16,n-1))
            a = (t[1],p)
            b,k = learn26(x->eval26(a,x),n,rng)
            @test canonical26(a)==canonical26(b)
            @test k>=1
            @test all(1:10) do _
                x = rand(rng,E24,n)
                eval26(a,x)==eval26(b,x)
            end
        end
    end
    @test learn26(x->zero(GF16),8,Xoshiro(1);limit=2)==(nothing,18)
    @test_throws ArgumentError learn26(identity,6,Xoshiro(1))
    @test eval26((collect(1:8),E24[1:7]),E24)==tree24(products25(E24,Tuple(1:8)),Tuple(E24[[1,2,5,3,4,6,7]]))
end
