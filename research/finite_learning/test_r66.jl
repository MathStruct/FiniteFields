using Test
include("bench_r66.jl")
@testset "R66 matched shapes" begin
    for n in (512,768), seed in 6501:6506
        b = teacher65(Xoshiro(seed),n,:balanced)
        @test isequal(teacher66(seed,n,2),teacher65(Xoshiro(seed),n,:quartets))
        @test isequal(teacher66(seed,n,8),b)
        for level in 2:8
            a = teacher66(seed,n,level)
            m = n >> level
            @test a.edges[1:n-m] == b.edges[1:n-m]
            @test a.offsets == b.offsets
            @test sort(collect(Iterators.flatten(a.edges))) == 1:2n-2
            heights = zeros(Int,n)
            for (i,j) in a.edges
                push!(heights,1+max(heights[i],heights[j]))
            end
            @test last(heights)==level+m-1
        end
    end
    @test_throws ArgumentError teacher66(1,512,1)
    @test_throws ArgumentError teacher66(1,768,9)
    @test probe66(6501,512,2).status == :missing
    @test probe66(6501,512,8).status == :certified
end
