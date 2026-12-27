using Test, JET
include("r20_experiment.jl")

@testset "R20" begin
    for F in (GF2, GF4)
        E = collect(elements(F))
        s = trial(F,:tree,1)
        for ε in (0.,0.1,1.)
            @test all(z -> sum(y -> channel20(z,y,length(E),ε), E) ≈ 1, E)
            for row in s.train[1:4]
                t = table20(E,row,ε)
                for I in CartesianIndices(t)
                    @test t[I] == channel20(predict(:tree,E[collect(Tuple(I))],row[1]),row[2],length(E),ε)
                end
                a = exact20(E,[row],ε)
                b = bp20(E,[row],ε)
                @test b.ok
                @test a.joint ≈ b.joint
                @test a.marg ≈ b.marg
                @test sum(a.joint) ≈ 1
                for (x,_) in s.test
                    p = forecast20(E,a.joint,x,ε)
                    @test sum(p) ≈ 1
                    @test p ≈ forecast20(E,b.joint,x,ε)
                end
            end
        end
        x,y = first(s.train)
        bad = [(x,y),(x,y+one(F))]
        @test_throws DomainError exact20(E,bad,0.)
        @test_throws DomainError bp20(E,bad,0.)
        consistent = s.train[1:3]
        approx = bp20(E,consistent,0.).joint
        @test all(iszero,approx[exact20(E,consistent,0.).joint .== 0])
        @test_throws DomainError channel20(y,y,length(E),-0.1)
        @test !bp20(E,s.train,0.1;cap=1,tol=0.).ok
        @test sum(bp20(E,bad,0.1).joint) ≈ 1
    end
end

@testset "Shared weights and diagnostics" begin
    E = collect(elements(GF4))
    rows = trial(GF4,:tree,3).train[1:4]
    a = exact20(E,rows,0.1)
    weights = [27.0^(4-errors(:tree,(i,j,k),rows)) for i in E,j in E,k in E]
    @test a.joint ≈ weights ./ sum(weights)
    @test a.joint ≈ exact20(E,reverse(rows),0.1).joint
    t = table20(E,first(rows),0.1)
    @test_opt message20(t,fill(0.25,4,3),1)
    @test_opt forecast20(E,a.joint,first(rows)[1],0.1)
    @test score20(E,[(first(rows)[1],E[1])],x->fill(0.25,4)) == (1.,0.75,0.75)
end
