using Test
include("r34_experiment.jl")

@testset "Certified discovery" begin
    @test_throws ArgumentError learn34(identity,1,Xoshiro(1))
    for n in (2,3,8,32,128), shape in (:random,:comb), seed in 1:10
        a = teacher29(Xoshiro(seed),n,shape;nonzero=true)
        calls = Ref(0)
        f = x->(calls[]+=1; eval26(a,x))
        @test all(!iszero,record33(f,live34(a),1:n)[2:end])
        budget = 1+n+binomial(n,2)
        calls[] = 0
        @test certify34(f,a)
        @test calls[] == budget
        b = deepcopy(a)
        b.offsets[1] = first(v for v in E24[2:end] if v!=a.offsets[1])
        for proposal in (a,b,nothing)
            calls[] = 0
            r = finish34(f,n,Xoshiro(seed),proposal)
            @test (r.fallback>0) == (proposal!==a)
            @test calls[] == r.certificate+r.fallback
            @test canonical26(r.tree)==canonical26(a)
        end
        calls[] = 0
        r = learn34(f,n,Xoshiro(seed))
        @test calls[] == r.calls == r.discovery+r.certificate+r.fallback
        @test canonical26(r.tree)==canonical26(a)
    end
    # Same output and singles at the candidate live point, different mixed differences.
    a = Tree29([(1,2),(3,4),(5,6)],[one(GF16),one(GF16),one(GF16)+E24[3]^2])
    b = Tree29([(1,4),(3,2),(5,6)],copy(a.offsets))
    x = live34(a)
    @test record33(z->eval26(a,z),x,1:4)==record33(z->eval26(b,z),x,1:4)
    @test !certify34(x->eval26(b,x),a)
end
