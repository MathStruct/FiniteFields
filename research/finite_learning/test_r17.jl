using Test, JET
include("r17_experiment.jl")

# Differentiate expanded polynomials, dropping squared parameter terms.
function expanded(k,p,(a,b,c,d))
    k == :linear && return (a,b,c,d)
    u = one(a)
    k == :tree && return (c*d+p[2],a*b+p[1],u)
    k == :shared && return (a*b+c*d,u)
    (c*p[3]+d*p[2],a*b*d+p[1]*d+p[3],a*b*c+p[1]*c+p[2],u)
end

@testset "R17" begin
    for F in (GF2,GF4,GF16)
        E = collect(elements(F))
        @test iszero(first(E)) && issorted(FiniteFieldArithmetic.bits.(E))
        start = ntuple(_ -> zero(F),4)
        for (i,y) in enumerate(E[2:end])
            row = [((one(F),zero(F),zero(F),zero(F)),y)]
            r = fit(:coordinate,:linear,start,row)
            @test r.work == i+1 && r.err == 0 && r.model[1] == y
        end
        for x in E
            z = Jet(x,(one(x),))
            w = prod(_ -> z,E)
            @test w.v == x && w.d == (zero(x),) && w.d != z.d
        end
        for k in KINDS
            s = trial(F,k,1)
            p = s.initial
            @test_opt formal(k,p,first(s.train)[1])
            for (x,y) in s.train
                z = formal(k,p,x)
                @test z.v == predict(k,p,x) && z.d == expanded(k,p,x)
            end
            n = length(s.train)
            for m in METHODS
                r = fit(m,k,p,s.train,7)
                @test n <= r.work <= 7n
                @test loss(r,k,s.train) == r.err
                @test r.err <= fit(m,k,p,s.train,1).err
            end
        end
    end
    z,o = zero(GF2),one(GF2)
    x = (o,o,o,o)
    p = (z,z,z,z)
    rows = [(x,o)]
    @test fit(:coordinate,:linear,p,rows,4).model == p
    @test fit(:coordinate,:linear,p,rows,5).model == (o,z,z,z)
    @test fit(:coordinate,:linear,p,[rows[1],(x,z)]).model == p
    @test fit(:formal,:linear,p,rows,2).model == p
    @test fit(:formal,:linear,p,[((o,z,z,z),o)],3).model == (o,z,z,z)
    @test_throws ArgumentError fit(:other,:linear,p,rows)
    @test_throws ArgumentError fit(:random,:linear,p,rows,0)
end
