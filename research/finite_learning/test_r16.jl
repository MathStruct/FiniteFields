using Test, JET, Random, FiniteFieldArithmetic
include("r16_experiment.jl")

function reference(kind, p, (a,b,c,d))
    g(x,y,w) = x*y+w
    kind == :linear && return sum(p .* (a,b,c,d))
    l = g(a,b,p[1])
    kind == :rejoin && return g(g(l,c,p[2]),g(l,d,p[3]),p[4])
    g(l,g(c,d,p[kind == :shared ? 1 : 2]),p[end])
end

function check(F, kind)
    E = collect(elements(F))
    q = length(E)
    s = trial(F,kind,1)
    r = trial(F,kind,1; control=true)
    @test trial(F,kind,1) == s
    @test s.initial == r.initial
    @test length(s.initial) == (kind == :tree ? 3 : kind == :shared ? 2 : 4)
    parts = (:train,:validation,:test)
    @test map(k -> length(s[k]),parts) == (q^4÷2,q^4÷4,q^4÷4)
    @test all(k -> first.(s[k]) == first.(r[k]),parts)
    batch = vcat(s.train,s.validation,s.test)
    @test length(unique(first.(batch))) == q^4
    @test !allequal(last.(batch))
    @test last.(vcat(r.train,r.validation,r.test)) != last.(batch)
    @test errors(kind,s.initial,empty(batch)) == 0
    @test_opt errors(kind,s.initial,s.train)
    if q <= 4
        totals = Int[]
        for p in Iterators.product(ntuple(_ -> E,length(s.initial))...)
            n = count(((x,y),) -> reference(kind,p,x) != y,batch)
            @test errors(kind,p,batch) == n
            push!(totals,n)
        end
        @test minimum(totals) == 0
    end
end

@testset "R16" begin
    for F in (GF2,GF4,GF16), kind in KINDS
        check(F,kind)
    end
    @test_throws ArgumentError trial(GF2,:other,1)
    @test any(trial(GF2,:linear,i).rejected > 0 for i in 1:128)
    x = ntuple(_ -> zero(GF2),4)
    @test errors(:tree,x[1:3],fill((x,one(GF2)),2)) == 2
end
