using Test
include("r47_experiment.jl")
@testset "R47 divergence" begin
    a = Tree29([(1,2),(3,4)],ones(GF16,2))
    z,o = zero(GF16),one(GF16)
    @test locate47(a,[(2,3,z,z)]) == (:structure,1,2,3,z,z)
    @test locate47(a,[(2,1,z,z),(4,3,z,z)]) == (:offset,2,4,3,z,z)
    @test locate47(a,[(2,1,z,z)]) == (:stall,2,3,4,z,o)
    x = ones(GF16,3,192)
    x[1,25] = z
    x[2,97] = z
    r = evidence47(a,x,[(1,3,z,z)])
    @test r.rows == (24,24,48,96)
    @test r.bad == (24,24,48,96)
    @test !r.passes
    r = evidence47(a,x,[(1,2,z,z)])
    @test r.rows == (24,24,48,96)
    @test r.bad == (0,0,0,0)
    @test r.passes
    b = replay47(8,128,4601)
    @test b.discovery == 6914
    @test (b.kind,b.step,b.i,b.j)==(:structure,32,159,150)
    @test b.rows==(1,1,1,4)
    @test b.bad==(0,0,0,4)
    @test !b.passes
end
