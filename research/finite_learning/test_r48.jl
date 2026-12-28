using Test
include("r48_experiment.jl")
@testset "R48 defer silent leaves" begin
    x = ones(GF16,4,24)
    for (live,expected) in ((0,(1,2)),(3,(3,4)))
        trace = Tuple{Int,Int}[]
        probe(i,k) = GF16(i>=live && live>0 && k==24)
        observe(i,j,u,v) = push!(trace,(i,j))
        propose37(x,zeros(GF16,24),probe,3;observe,choose=chooser48(4,true,BitVector([live==0 || i<live for i in 1:4])))
        @test first(trace)==expected
    end
    for (n,k) in ((2,0),(32,2),(128,4),(128,8))
        a = teacher45(Xoshiro(4601),n,k)
        f = x->eval26(a,x)
        b = learn46(f,n,Xoshiro(14601))
        for defer in (false,true)
            r = run48(a,14601,defer)
            @test r.kind in (:structure,:offset,:stall,:exact)
            @test (r.kind==:exact)==iszero(r.fallback)
            defer || @test (r.calls,r.columns)==(b.calls,b.columns)
        end
    end
end

@testset "R48 first divergence moves on a paired teacher" begin
    a = teacher45(Xoshiro(4607),256,4)
    b = run48(a,14607,false)
    r = run48(a,14607,true)
    @test (b.kind,b.step,b.calls)==(:structure,3,673276)
    @test (r.kind,r.step,r.calls)==(:structure,13,673302)
end
