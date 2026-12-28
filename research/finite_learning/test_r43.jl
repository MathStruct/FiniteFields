using Test
include("r43_experiment.jl")
@testset "R43 cached majority" begin
    for z in 0:6
        @test floor43((i,k)->2(k-1)+i<=z ? 0 : 1,2)==(z>3 ? 5 : 3)
    end
    choices = Set{Int}()
    for shape in (:random,:comb), n in (2,32,128), seed in 4301:4303
        a = teacher29(Xoshiro(seed),n,shape;nonzero=true)
        calls = Ref(0)
        f(x) = (calls[]+=1; eval26(a,x))
        r = learn43(f,n,Xoshiro(seed+10000))
        cached = discover37(x->eval26(a,x),n,Xoshiro(seed+10000);last_target=2)
        @test r.selected==(count(iszero,cached.d[:,1:3]) > 3n÷2 ? 5 : 3)
        push!(choices,r.selected)
        @test calls[]==r.calls
        @test canonical26(r.tree)==canonical26(a)
        ref = learn42(x->eval26(a,x),n,Xoshiro(seed+10000),r.selected)
        @test (r.discovery,r.calls,r.retries)==(ref.discovery,ref.calls,ref.retries)
    end
    @test choices==Set([3,5])
end
