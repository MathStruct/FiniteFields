using Test
include("r13_experiment.jl")

@testset "R13" begin
    F = nim_field(4)
    X = field_elements(F)
    bank = hypotheses(X, :mobius)
    @test size(bank.labels) == (3840,16)
    @test length(unique(eachrow(bank.labels))) == 3840
    @test count(==(1),bank.ds) == 4
    ids = collect(eachindex(bank.ds))
    for (i,k) in enumerate((240,16))
        filter!(j -> bank.labels[j,i] == bank.labels[1,i],ids)
        @test length(ids) == k
    end
    pick = choose(:adaptive,collect(3:16),[1,2],[4],X,bank,ids)
    pairs(i) = sum(bank.labels[j,i] != bank.labels[k,i] for j in ids, k in ids)
    @test pairs(pick) == maximum(pairs,3:16)
    @test choose(:fresh,collect(1:16),Int[],[1],X,bank,ids) == 5
    @test choose(:control,[1,6,7,8,9,10,11,12,13,14,15,16],[5],[1],X,bank,ids) in
        [i for i in 6:16 if orbit_mass(X[[5,i]],1)==4]
    for kind in (:mobius,:quadratic)
        B = kind == :mobius ? bank : hypotheses(X,kind)
        @test size(B.labels,1) == (kind == :mobius ? 3840 : 15^2*16^3)
        for policy in policies
            @test all(d -> first(trial13(X,B,kind,d,2,policy,false,1)).input ==
                first(trial13(X,B,kind,1,2,policy,false,1)).input, (2,4))
        end
        for policy in policies, known in (true,false)
            rows = trial13(X,B,kind,1,1,policy,known,10)
            @test all(r -> r.survivors >= 1 && (!r.unique_fit || r.scope == 0 || r.exact),rows)
            @test last(rows).exact && last(rows).degree_ok
            @test length(unique(r.input for r in rows)) == 10
            @test last(rows).unique_fit
        end
    end
end

@testset "R13 pole values" begin
    X = field_elements(nim_field(4))
    for kind in (:mobius,:quadratic)
        Y,poles,h = teacher(X,kind,2,7)
        fit = decode13(kind,X,Y,[h])
        @test fit.cert
        @test [predict_fraction(kind,fit.P,fit.Q,x) for x in X] == Y
        for i in findall(poles)
            bad = copy(Y)
            bad[i] += one(eltype(X))
            @test isnothing(decode13(kind,X,bad,[h]))
        end
    end
end
