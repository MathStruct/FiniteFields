using Test
include("bench_r65.jl")
@testset "R65 branching" begin
    for n in (16,512,768), shape in (:pairs,:quartets,:balanced)
        a = teacher65(Xoshiro(6501),n,shape)
        @test isequal(a,teacher65(Xoshiro(6501),n,shape))
        @test length(a.offsets)==length(a.edges)==n-1
        @test all(!iszero,a.offsets)
        @test sort(collect(Iterators.flatten(a.edges))) == 1:2n-2
        heights = zeros(Int,n)
        for (i,j) in a.edges
            push!(heights,1+max(heights[i],heights[j]))
        end
        @test last(heights)==(shape==:pairs ? n÷2 : shape==:quartets ? n÷4+1 : ceil(Int,log2(n)))
        n==16 && @test run63(learn37,a,n,6501).calls >= run63(learn63,a,n,6501).calls
    end
    @test_throws ArgumentError teacher65(Xoshiro(1),15,:balanced)
    @test_throws ArgumentError teacher65(Xoshiro(1),16,:unknown)
end

@testset "R65 matched lower levels and odd carries" begin
    leaves = randperm(Xoshiro(6501),20)
    q = teacher65(Xoshiro(6501),20,:quartets)
    b = teacher65(Xoshiro(6501),20,:balanced)
    @test q.offsets == b.offsets
    @test q.edges[1:15] == b.edges[1:15] ==
        vcat([(leaves[i],leaves[i+1]) for i in 1:2:19],
             [(21,22),(23,24),(25,26),(27,28),(29,30)])
    @test q.edges[16:end] == [(31,32),(36,33),(37,34),(38,35)]
    @test b.edges[16:end] == [(31,32),(33,34),(36,37),(38,35)]
end
