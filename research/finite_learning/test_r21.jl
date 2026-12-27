using Test, JET
include("r21_experiment.jl")
@testset "R21" begin
    for (F,G) in ((GF2,GF4),(GF4,GF16))
        lift(x) = embed21(G,x)
        E = collect(elements(F))
        @test lift(zero(F)) == zero(G)
        @test lift(one(F)) == one(G)
        for a in E,b in E
            @test lift(a+b) == lift(a)+lift(b)
            @test lift(a*b) == lift(a)*lift(b)
        end
        for p in Iterators.product(E,E,E)
            @test all(x -> lift(predict(:tree,p,x)) == predict(:tree,lift.(p),lift.(x)),
                      Iterators.product(E,E,E,E))
            q = embed21.(GF16,p)
            @test q == embed21.(GF16,lift.(p))
            promoted = embed21.(GF16,lift.(p))
            @test all(x -> predict(:tree,q,x) == predict(:tree,promoted,x),
                      Iterators.product(E21,E21,E21,E21))
        end
    end
    for d in (1,2,4)
        s = data21(d,1)
        @test all(x -> x^(2^d)==x,s.teacher)
        @test d==1 || any(x -> x^(2^(d÷2))!=x,s.teacher)
        @test isempty(intersect(first.(s.train),first.(s.test)))
        for (name,plan) in plans21(1)
            @test sum(last,plan)==180
            @test all(i -> issubset(plan[i][1],plan[i+1][1]),1:length(plan)-1)
            r = fit21(plan,s.train)
            @test r.passes <= 181
            @test r.err == errors(:tree,r.model,s.train)
            @test all(in(last(plan)[1]),r.model)
            @test r.err <= errors(:tree,ntuple(_ -> zero(GF16),3),s.train)
        end
    end
    @test_opt fit21(first(plans21(1))[2],data21(1,1).train)
end
