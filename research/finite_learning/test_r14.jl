using Test, JET
include("r14_experiment.jl")

function check_field(F)
    X = collect(elements(F))
    @test_throws ArgumentError ASRelation(zero(F), one(F))
    for b in X, c in X
        iszero(b) && continue
        R = ASRelation(b,c)
        for x in X
            roots = forward_roots(R,x)
            @test length(roots) == (iszero(field_trace(b*x+c)) ? 2 : 0)
            isempty(roots) && continue
            @test roots[1]+roots[2] == one(F)
            @test all(y -> inverse_image(R,y) == x, roots)
        end
    end
    rng = Xoshiro(14)
    for d in divisors_of(degree(F)), R in (target(rng,F,d), ASRelation(one(F),zero(F)))
        truth = oracle(R,X)
        pool = observations(rng,truth,X,:single_first)
        xs, ys = first.(pool[1:2]), last.(pool[1:2])
        V,z = training_system(xs,ys)
        @test V*[R.b,R.c]-z == residual.(Ref(R),xs,ys)
        other = ASRelation(R.b,R.c+one(F))
        @test V*[other.b,other.c]-z == residual.(Ref(other),xs,ys) == ones(F,2)
        @test learn_relation(xs,ys,F,:relation_fixed) == (R,degree(F))
        @test learn_relation(xs,ys,F) == (R,true_degree(R))
        @test first(learn_relation(fill(xs[1],2),truth[xs[1]],F,:relation_fixed)) === nothing
        @test score(R,truth,X,:relation_srm).branch_recall == 1
        @test score(R,truth,X,:single_root).branch_recall == 0.5
        @test all(p -> length(forward_roots(R,first(p))) == 2, pool)
        counts = generate(rng,R,X,4096)
        @test sum(values(counts)) == 4096
        @test all(p -> iszero(residual(R,p...)),keys(counts))
        @test length(counts) == length(X)
        @test_opt target_modules=(Main,) generate(rng,R,X,4096)
        for regime in (:uniform,:single_random)
            obs = observations(rng,truth,X,regime)
            @test all(p->last(p) in truth[first(p)],obs)
            @test length(unique(obs)) == length(obs) == (regime == :uniform ? length(X) : length(X)÷2)
            @test length(unique(first.(obs))) == length(X)÷2
        end
        @test_opt forward_roots(R,xs[1])
        @test_opt inverse_image(R,ys[1])
        @test_opt training_system(xs,ys)
        @test_opt fixed_solve(V,z)
        # Like test_r5, scope SRM to the solver. DynNim.to_static dispatches on runtime degree.
        @test_opt target_modules=(SubfieldLattice,) srm(V,z,divisors_of(degree(F)); unique=true)
    end
end

@testset "R14" begin
    check_field(nim_field(4))
    check_field(nim_field(6))
end

@testset "Shared prefixes and scoring" begin
    rows,samples = NamedTuple[],NamedTuple[]
    trial!(rows,samples,nim_field(4),4,1)
    @test length(rows) == 13*7
    @test all(r->r.method != :relation_srm || r.rank < 2 ||
        (r.returned_d == r.d_true && r.forward_exact && r.inverse_exact), rows)
    @test all(r->r.method in METHODS[1:3] || r.branch_recall <= 0.5,rows)
    @test any(s->s.exact,samples)
    @test all(r->r.method == :single_root || r.fit == !r.abstain,rows)
    @test thresholds(filter(r->r.method==:relation_fixed,rows),:exact_relation) == "2/2"
    F = nim_field(4)
    z = [zero(F)]
    @test learn_relation(z,z,F) == (nothing,0)
    @test learn_relation(z,z,F,:relation_srm_loose) == (nothing,1)
    @test_throws ArgumentError learn_relation(z,z,F,:typo)
    for s in filter(s->s.exact,samples)
        @test worst_branch(s.freq)[1] < 0.15
        @test s.tv ≈ sum(abs.(s.freq .- 256))/(2DRAWS)
    end
    @test all(s->!s.exact || (s.precision == s.recall == 1 && sum(s.freq)==DRAWS),samples)
end

@testset "Diagnostic edge cases" begin
    F = nim_field(6)
    X = collect(elements(F))
    b,c = (first(x for x in X if minimal_degree(x)==d) for d in (2,3))
    R = ASRelation(b,c)
    obs = observations(Xoshiro(14),oracle(R,X),X,:single_first)
    @test learn_relation(first.(obs),last.(obs),F) == (R,6)
    @test learn_relation([b],[zero(F)],F) == (nothing,1)
    @test !degree_match((abstain=true,returned_d=1,d_true=1))
    @test worst_branch([3,1,0,0,5,5]) == (0.25,4)
    s = diagnostics(ASRelation(b,c+one(F)),oracle(R,X),X,1)
    @test s.recall == s.precision == 0 && s.tv == 1
end
