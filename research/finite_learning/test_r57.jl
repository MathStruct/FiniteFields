using Test
include("r57_experiment.jl")

@testset "R57 ordered buffer reuse" begin
    moves = Tuple{GF16,GF16}[]
    for a in E24, b in E24
        r = [zero(GF16),a,b]
        row = [zero(GF16),one(GF16)]
        expected = candidates54(nothing,r,row,1,2)
        @test candidates54(moves,r,row,1,2) === moves
        @test moves == expected
        resize!(moves,3)
    end
    for cap in (16,256)
        a = teacher45(Xoshiro(5601),256,8)
        f = x->eval26(a,x)
        rng = Xoshiro(15601)
        rand(rng,E24[2:end],256,24)
        baseline = learn54(f,256,copy(rng),cap)
        result = learn57(f,256,rng,cap)
        @test sum(result.tries)>1
        @test canonical26(result.tree)==canonical26(a)
        for key in keys(result)
            key == :tree && continue
            @test result[key]==baseline[key]
        end
    end
end
