using Test
include("r51_experiment.jl")

@testset "Two-row retargeting" begin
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
        mode = retarget51(f,x,A,r,[1])
        @test mode==(n==16 ? :two : :one)
        @test calls[]==(mode==:two ? 2n-3 : n-1)
        @test x[1]!=one(GF16)
        @test all(!iszero,record33(oracle,x,A)[2:end])
    end
    @test_throws ArgumentError learn51(identity,1,Xoshiro(1))
    hits = 0
    for n in (2,3,4,8,16,32,64), k in (0,1,4,8), seed in 1:15
        a = teacher45(Xoshiro(seed),n,k)
        calls = Ref(0)
        f = x->(calls[]+=1; eval26(a,x))
        r = learn51(f,n,Xoshiro(seed+10000))
        @test r.calls==calls[]
        @test canonical26(a)==canonical26(r.tree)
        @test binomial(n,2)<=r.pair_calls<=r.calls
        @test 0<=r.two<=r.attempts<=r.full+r.two<=r.retargets
        hits += r.retargets-r.full
    end
    @test hits>0
end

@testset "Inferred triples" begin
    for seed in 1:30
        a = teacher45(Xoshiro(seed),8,4)
        f = x->eval26(a,x)
        x = ones(GF16,8)
        A = randperm(Xoshiro(seed),8)
        r = record33(f,x,A)
        any(iszero,r[2:end]) && continue
        for i in 1:3, j in 4:6, k in 7:8
            b,c,d = (mixed33(f,x,A,r,p,q) for (p,q) in ((i,j),(i,k),(j,k)))
            x[A[k]] += one(GF16)
            shifted = mixed33(f,x,A,record33(f,x,A),i,j)
            x[A[k]] += one(GF16)
            @test triple51(r,i,j,k,b,c,d)==b+shifted
        end
    end
end

@testset "Reusing blocked rows" begin
    # The first 15 side leaves forbid every change to leaf 1.
    # Leaf 17 only scales those derivatives, so it cannot help.
    n = 17
    spine = vcat(one(GF16),filter(!=(one(GF16)),E24[2:end]),one(GF16))
    edges = [(i==1 ? 1 : n+i-1,i+1) for i in 1:n-1]
    offsets = [spine[i]+(i==n-1 ? zero(GF16) : spine[i+1]) for i in 1:n-1]
    teacher = Tree29(edges,offsets)
    oracle = x->eval26(teacher,x)
    A = [1;17;2:16]
    for (S,expected) in (([1],:double_full),(collect(1:n),:single_full))
        x = ones(GF16,n)
        calls = Ref(0)
        f = x->(calls[]+=1; oracle(x))
        @test retarget51(f,x,A,record33(oracle,x,A),S)==expected
        @test calls[]==binomial(n,2)
        @test all(!iszero,record33(oracle,x,A)[2:end])
    end
end
