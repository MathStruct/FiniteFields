using Test
include("r41_experiment.jl")

@testset "first error" begin
    z,o = zero(GF16),one(GF16)
    a = Tree29([(1,2),(3,4),(5,6)], [o,o+E24[3],o])
    trace = [(4,3,z,z),(2,1,z,z),(6,5,o,a.offsets[2])]
    @test label41(a,trace,o)==(:exact,0,-1)
    @test label41(a,trace,z)==(:root,4,-1)
    @test label41(a,trace,nothing)==(:root_stall,4,-1)
    @test label41(a,trace[1:2],nothing)==(:stall,3,-1)
    @test label41(a,[trace[1:2]; (6,5,o,o)],nothing)==(:offset,3,2)
    @test label41(a,[(1,3,z,z)],nothing)==(:structure,1,0)
    @test label41(a,[trace[1],(5,1,o,z)],nothing)==(:structure,2,1)
    for n in (2,8,32), shape in (:random,:comb), start in 2:3, seed in 1:10
        teacher = teacher29(Xoshiro(seed),n,shape;nonzero=true)
        r = trace41(teacher,Xoshiro(seed),start)
        plain = discover37(x->eval26(teacher,x),n,Xoshiro(seed);dense=start,start,last_target=start)
        @test isequal(r.tree,plain.tree)
        @test r.discovery==plain.discovery
        @test (r.kind==:exact)==(!isnothing(r.tree) && canonical26(r.tree)==canonical26(teacher))
    end
end
