using Test
include("r59_experiment.jl")

@testset "R59 private evaluation workspace" begin
    rng = Xoshiro(5900)
    for n in (2,7,32,256,512), shape in (:random,:comb)
        a = teacher29(rng,n,shape)
        f,g = oracle59(a),oracle59(a)
        @test f.v !== g.v
        @test_throws DimensionMismatch f(zeros(GF16,n-1))
        @test_throws DimensionMismatch f(zeros(GF16,n+1))
        for x in (zeros(GF16,n),ones(GF16,n),rand(rng,E24,n),zeros(GF16,n))
            saved = copy(x)
            @test f(x)==g(x)==eval26(a,x)
            @test x==saved
        end
    end
    a = teacher45(Xoshiro(5601),256,8)
    rng = Xoshiro(15601)
    rand(rng,E24[2:end],256,24)
    base = learn58(x->eval26(a,x),256,copy(rng),256)
    result = learn58(oracle59(a),256,rng,256)
    @test isequal(result.tree,base.tree)
    @test canonical26(result.tree)==canonical26(a)
    for key in keys(result)
        key==:tree && continue
        @test result[key]==base[key]
    end
end
