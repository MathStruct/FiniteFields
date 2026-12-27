using Test
include("r22_experiment.jl")
@testset "R22" begin
    for w in (2,4), d in (1,2), tied in (false,true)
        s = grid22(0,w,d,tied,128)
        p = s.teacher
        E = collect(elements(GF4))
        for a in (p,zero.(p))
            ref = [loss22(s,move18(a,E,i),s.train) for i in 1:slots(a,E)]
            for mode in (:cached,:tables)
                @test sweep22(s,a,E,mode) == ref
            end
        end
        if w==2 && d==1 && !tied
            @test all(x->infer22(s,p,x)==predict(:tree,p,x),first.(s.all))
        end
        @test length(s.all)==256
        @test isempty(intersect(first.(s.train),first.(s.test)))
    end
end
