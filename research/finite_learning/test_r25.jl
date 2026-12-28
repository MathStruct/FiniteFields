using Test
include("r25_experiment.jl")
@testset "Hidden balanced trees" begin
    @test length(unique(trees25)) == 315
    @test all(t->sort(collect(t))==collect(1:8),trees25)
    @test length(unique(t[1:2] for t in trees25)) == 7
    z = ntuple(_->zero(GF16),7)
    cube = [ntuple(i->E24[1+((k>>(i-1))&1)],8) for k in 0:255]
    for (p,n) in ((z,315),(ntuple(_->one(GF16),7),1),
                  ((one(GF16),one(GF16),zero(GF16),one(GF16),one(GF16),zero(GF16),zero(GF16)),3))
        rows = [(x,tree24(products25(x,trees25[end]),p)) for x in cube]
        fits,unknown = learn25(rows)
        @test unknown==0
        @test length(fits)==n
        @test (trees25[end],p) in fits
        @test allequal(signature25.(fits))
        @test learn25(rows[1:1]) == (empty(fits),315)
        @test learn25([rows; [(cube[1],rows[1][2]+one(GF16))]]) == (empty(fits),0)
    end
    @test signature25((trees25[1],z)) != signature25((trees25[1],ntuple(_->one(GF16),7)))
end
