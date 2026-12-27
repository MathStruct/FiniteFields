using Test, JET
include("r18_experiment.jl")

@testset "R18" begin
    for F in (GF2,GF4,GF16)
        E = collect(elements(F))
        @test index18.(E) == 1:length(E)
        C = zeros(Int,length(E),length(E))
        joint!(C,E,(v,w)->Int(v+w != zero(F)))
        @test all(C[i,i]==0 for i in eachindex(E))
        @test C[1,2]+C[2,1]==2
        for k in (:tree,:shared,:rejoin)
            s = trial(F,k,1)
            rows = s.train[1:8]
            bases = F == GF2 ? Iterators.product(ntuple(_->E,width(k))...) : [s.initial]
            for p in bases, batch in (empty(rows),rows,[rows[1],rows[1]])
                oracle = direct18(k,p,batch,E)
                @test scores18(k,p,batch,E,:pair) == oracle
                @test cached18(k,p,batch,E) == oracle
                firstzero = findfirst(iszero,oracle[2:end])
                @test cached18(k,p,batch,E;stop=true) ==
                      oracle[1:(isnothing(firstzero) ? end : firstzero+1)]
            end
        end
    end
    z,o = zero(GF2),one(GF2)
    rows = [((z,z,z,z),o)]
    E = [z,o]
    @test scores18(:shared,(z,z),rows,E,:independent) == [1,1,0]
    @test scores18(:shared,(z,z),rows,E,:pair) == [1,0,0]
    for mode in (:cached,:pair)
        @test run18(:shared,(z,z),rows,E,mode) == (model=(o,z),err=0)
    end
    for k in (:tree,:shared,:rejoin)
        s = trial(GF4,k,1)
        E4 = collect(elements(GF4))
        @test_opt scores18(k,s.initial,s.train,E4,:pair)
        @test_opt cached18(k,s.initial,s.train,E4)
        exact = compare18(devnull,k,s.initial,s.train,E4,1,false)
        @test run18(k,s.initial,s.train,E4,:cached) == exact
        @test run18(k,s.initial,s.train,E4,:pair) == exact
    end
    s = trial(GF4,:rejoin,1)
    E4 = collect(elements(GF4))
    z4 = zero(GF4)
    p = s.initial
    approx = scores18(:rejoin,p,s.train,E4,:independent)
    for (i,h) in enumerate(E4)
        expected = sum(s.train) do ((a,b,c,d),y)
            branch(u,v) = ((a*b+p[1]+u)*c+p[2])*((a*b+p[1]+v)*d+p[3])+p[4] != y
            branch(h,z4)+branch(z4,h)-branch(z4,z4)
        end
        @test approx[i] == expected
    end
end
