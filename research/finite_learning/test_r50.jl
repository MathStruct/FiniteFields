using Test
include("r50_experiment.jl")

@testset "One-row retargeting" begin
    # With side leaves one, the successive spine values before each
    # product are precisely the increments forbidden by the side leaves.
    for n in (1,2,15,16)
        x = ones(GF16,n)
        spine = vcat(one(GF16),filter(!=(one(GF16)),E24[2:end]))[1:n-1]
        edges = [(i==1 ? 1 : n+i-1,i+1) for i in 1:n-1]
        offsets = [spine[i]+(i==n-1 ? zero(GF16) : spine[i+1]) for i in 1:n-1]
        oracle = n==1 ? first : x->eval26(Tree29(edges,offsets),x)
        A = collect(1:n)
        r = record33(oracle,x,A)
        calls = Ref(0)
        f = x->(calls[]+=1; oracle(x))
        cost,full = retarget50(f,x,A,r,[1])
        @test full==(n==16)
        @test calls[]==cost==(full ? binomial(n,2) : n-1)
        @test x[1]!=one(GF16)
        @test all(!iszero,record33(oracle,x,A)[2:end])
    end
    @test_throws ArgumentError learn50(identity,1,Xoshiro(1))
    hits = 0
    for n in (2,3,4,8,16,32,64), k in (0,1,4,8), seed in 1:15
        a = teacher45(Xoshiro(seed),n,k)
        calls = Ref(0)
        f = x->(calls[]+=1; eval26(a,x))
        r = learn50(f,n,Xoshiro(seed+10000))
        @test r.calls==calls[]
        @test canonical26(a)==canonical26(r.tree)
        @test binomial(n,2)<=r.pair_calls<=r.calls
        @test 0<=r.full<=r.retargets
        hits += r.retargets-r.full
    end
    @test hits>0
end
