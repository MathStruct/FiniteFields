using Test
include("bench_r60.jl")

@testset "R60 counterbalanced order" begin
    for seed in 6001:6006
        s = schedule60(seed)
        @test length(s)==32
        for n in (256,512), k in (4,8)
            rows = filter(x->x.n==n && x.k==k,s)
            @test sort([(x.shape_pos,x.pos,x.version) for x in rows]) ==
                sort(vec(collect(Iterators.product(1:2,1:2,(58,59)))))
            @test [x.rep for x in rows]==repeat(1:4,inner=2)
        end
        for block in 1:2
            rows = filter(x->x.block==block,s)
            @test unique(x.k for x in rows)==(iseven(seed+block) ? [4,8] : [8,4])
            @test unique(x.n for x in rows)==(iseven(seed+block) ? [256,512] : [512,256])
        end
    end
end
