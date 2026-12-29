using Test
include("bench_r61.jl")

@testset "gate scheduling" begin
    for n in (2,16,256,512), k in (4,8), seed in 6001:6006
        a = teacher45(Xoshiro(seed),n,k)
        b = byheight61(a)
        @test canonical26(a)==canonical26(b)
        @test all(max(i,j)<n+t for (t,(i,j)) in enumerate(b.edges))
        @test isequal(b,byheight61(b))
        heights = zeros(Int,n)
        for (i,j) in b.edges
            push!(heights,1+max(heights[i],heights[j]))
        end
        @test issorted(heights)
        n>=256 && @test !isequal(a,b)
        x = rand(Xoshiro(seed),E24,n)
        @test oracle59(b)(x)==oracle58(a)(x)
    end
    for pos in 1:4
        @test sort([order61(rep)[pos] for rep in 1:4])==collect(1:4)
        @test sort(collect(order61(pos)))==collect(1:4)
    end
end
