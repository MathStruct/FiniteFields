using Test
include("r24_experiment.jl")
@testset "R24" begin
    z,o = zero(GF16),one(GF16)
    p,rows = data24(42)
    @test constrained24(rows[1:1]) == (16^6,nothing)
    @test constrained24(fill(first(rows),8)) == (16^6,nothing)
    bad = [rows; (rows[1][1],rows[1][2]+o)]
    @test constrained24(bad) == (0,nothing)
    @test lifted24(bad)[2] == nothing
    grid = collect(Iterators.product(ntuple(_->(z,o),4)...))
    for t in (p,ntuple(_->z,7),ntuple(_->o,7))
        sample = [(x,tree24(x,t)) for x in vec(grid)]
        @test lifted24(sample) == (15,t)
        @test constrained24(sample) == (1,t)
        @test lifted24(sample[1:7])[2] == nothing
    end
    # A pure a*c term cannot occur alone in the residual.
    fake = [(x,prod(x)+x[1]*x[3]) for x in vec(grid)]
    @test lifted24(fake) == (15,nothing)
    @test constrained24(fake) == (0,nothing)
    for seed in 1:10
        t,s = data24(seed)
        @test constrained24(s) == (1,t)
        @test lifted24(s) == (15,t)
    end
end
