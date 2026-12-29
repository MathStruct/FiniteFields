using Test
include("bench_r62.jl")

@testset "R45 lookahead" begin
    for n in (2,3,16,257,512), k in (0,4,8), seed in 6001:6006
        a = teacher45(Xoshiro(seed),n,k)
        @test isequal(a,ahead62(a,0))
        @test isequal(byheight61(a),ahead62(a,n))
        for d in (1,2,4)
            b = ahead62(a,d)
            @test canonical26(a)==canonical26(b)
            @test all(max(i,j)<n+t for (t,(i,j)) in enumerate(b.edges))
            x = rand(Xoshiro(seed),E24,n)
            @test oracle59(b)(x)==oracle58(a)(x)
            spine = findall(e->e[1]>n,b.edges)
            for (s,t) in enumerate(spine)
                j = b.edges[t][2]
                j>n && @test count(<(j-n),spine)==max(0,s-d-1)
            end
        end
    end
    @test_throws ArgumentError ahead62(teacher45(Xoshiro(1),8,4),-1)
end
