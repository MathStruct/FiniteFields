using Test
include("r58_experiment.jl")
@testset "R58 filter capture" begin
    for cap in (16,256)
        a = teacher45(Xoshiro(5601),256,8)
        f = x->eval26(a,x)
        rng = Xoshiro(15601)
        rand(rng,E24[2:end],256,24)
        baseline = learn57(f,256,copy(rng),cap)
        result = learn58(f,256,rng,cap)
        @test sum(result.tries)>1
        @test canonical26(result.tree)==canonical26(a)
        for key in keys(result)
            key == :tree && continue
            @test result[key]==baseline[key]
        end
    end
end
