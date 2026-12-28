using Test
include("r36_experiment.jl")

@testset "Certified discovery" begin
    @test_throws ArgumentError learn36(identity,1,Xoshiro(1))
    for n in (2,3,8,32,128), shape in (:random,:comb), seed in 1:10
        a = teacher29(Xoshiro(seed),n,shape;nonzero=true)
        calls = Ref(0)
        f = x->(calls[]+=1; eval26(a,x))
        @test all(!iszero,record33(f,live34(a),1:n)[2:end])
        budget = 3n-2
        calls[] = 0
        @test certify36(f,a)
        @test calls[] == budget
        b = deepcopy(a)
        b.offsets[1] = first(v for v in E24[2:end] if v!=a.offsets[1])
        for proposal in (a,b,nothing)
            calls[] = 0
            r = finish34(f,n,Xoshiro(seed),proposal,certify36)
            @test (r.fallback>0) == (proposal!==a)
            @test calls[] == r.certificate+r.fallback
            @test canonical26(r.tree)==canonical26(a)
        end
        calls[] = 0
        r = learn36(f,n,Xoshiro(seed))
        @test calls[] == r.calls == r.discovery+r.certificate+r.fallback
        @test canonical26(r.tree)==canonical26(a)
    end
    # Same output and singles at the candidate live point, different mixed differences.
    a = Tree29([(1,2),(3,4),(5,6)],[one(GF16),one(GF16),one(GF16)+E24[3]^2])
    b = Tree29([(1,4),(3,2),(5,6)],copy(a.offsets))
    x = live34(a)
    @test record33(z->eval26(a,z),x,1:4)==record33(z->eval26(b,z),x,1:4)
    @test !certify36(x->eval26(b,x),a)
end

@testset "Representative pairs and local rejection" begin
    a = Tree29([(1,2),(3,4),(5,6)],ones(GF16,3))
    x = live34(a)
    probes = Tuple[]
    @test certify36(a) do y
        push!(probes,Tuple(findall(y .!= x)))
        eval26(a,y)
    end
    @test sort(probes) == sort([(),(1,),(2,),(3,),(4,),(1,2),(3,4),(1,3),(2,3),(1,4)])
    a.offsets[1] = zero(GF16)
    @test !certify36(error,a)
    for n in (3,4,8,16), seed in 1:30
        b = teacher29(Xoshiro(seed),n,:random;nonzero=true)
        c = teacher29(Xoshiro(seed+1),n,:comb;nonzero=true)
        f = x->eval26(b,x)
        @test certify36(f,c)==certify34(f,c)==(canonical26(b)==canonical26(c))
    end
end
