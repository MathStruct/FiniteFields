using Test
include("r53_experiment.jl")

@testset "Distinct normalized labels first" begin
    a,b,c = E24[2:4]
    r = GF16[zero(GF16),a,a,b,c,b,a,c]
    row = GF16[zero(GF16),a,b,b,b,a,b]
    # Ratios d_j/b_ij are 1,1,c/b,1,1,c/b.
    @test order53(1:7,r,[1],row)==[2,4,3,5,6,7]
    @test order53(1:7,r,[1,2,4],row)==[3,7,5,6]
    @test isempty(order53(1:7,r,collect(1:7),row))
    changed = 0
    for n in (4,32,128), seed in 1:10
        teacher = teacher45(Xoshiro(seed),n,8)
        f = x->eval26(teacher,x)
        res = learn53(f,n,Xoshiro(seed))
        @test canonical26(res.tree)==canonical26(teacher)
        @test res.changed<=res.tries[1]
        changed += res.changed
        if res.changed==0
            @test res.calls==learn52(f,n,Xoshiro(seed),4).calls
        end
    end
    @test changed>0
end
