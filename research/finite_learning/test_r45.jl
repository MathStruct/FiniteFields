using Test
include("r45_experiment.jl")
@testset "R45 paired attachments" begin
    for (n,k) in ((1,0),(4,-1),(4,9))
        @test_throws ArgumentError teacher45(Xoshiro(1),n,k)
    end
    for n in (2,3,17,64), k in 0:8
        a = teacher45(Xoshiro(42),n,k)
        @test length(a.edges)==length(a.offsets)==n-1
        @test all(!iszero,a.offsets)
        @test sort(collect(Iterators.flatten(a.edges)))==1:2n-2
        @test all(max(i,j)<n+t for (t,(i,j)) in enumerate(a.edges))
        @test count(e->maximum(e)<=n,a.edges)==1+fld((n-2)*k,16)
        spine = 2n-1
        while spine>n+1
            spine,side = a.edges[spine-n]
            @test side<=n || maximum(a.edges[side-n])<=n
        end
        @test spine==n+1
        calls = Ref(0)
        r = learn44(x->(calls[]+=1; eval26(a,x)),n,Xoshiro(10042))
        @test canonical26(r.tree)==canonical26(a)
        @test calls[]==r.calls
    end
end
