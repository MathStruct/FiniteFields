using Test
include("r23_experiment.jl")
@testset "R23" begin
    E = Stage22.E21
    z,o = E[1:2]
    xs = [(z,z,z,z),(o,o,z,z),(o,o,o,o)]
    for p in Iterators.product(E,E,E)
        rows = [(x,predict(:tree,p,x)) for x in xs]
        @test solve23(rows) == (3,p)
    end
    rows = [(x,z) for x in xs]
    @test solve23(rows[1:1]) == (1,nothing)
    @test solve23(rows[[1,1,2,2]]) == (2,nothing)
    @test solve23(rows[[1,1,2,2,3]]) == (3,(o,z,z))
    @test_throws ArgumentError solve23([rows; (xs[1],o)])
    @test_throws ArgumentError solve23(rows[1:0])
    for seed in 1:5
        r = Stage22.data21(4,seed)
        @test solve23(r.train) == (3,r.teacher)
        @test enum23(r.train,E) == r.teacher
    end
end
