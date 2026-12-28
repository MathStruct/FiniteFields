using Test
include("r38_experiment.jl")

@testset "reuse at a live point" begin
    for n in (2,3,8,32,128), shape in (:random,:comb), seed in 3001:3010
        a = teacher29(Xoshiro(seed),n,shape;nonzero=true)
        calls = Ref(0)
        f = x->(calls[]+=1; eval26(a,x))
        r = learn38(f,n,Xoshiro(seed+10000))
        @test canonical26(r.tree)==canonical26(a)
        @test calls[]==r.calls==r.discovery+r.certificate+r.fallback
        @test r.fallback==0 && r.certificate+r.reused==3n-2
        @test 0<=r.reused<=n+1
        n==2 && @test r.reused==3
    end
end

@testset "partial transcript and rejection" begin
    a = Tree29([(1,2),(4,3)],ones(GF16,2))
    f = x->eval26(a,x)
    x = hcat(ones(GF16,3),live34(a),live34(a))
    y = map(f,eachcol(x))
    seen = Bool[1 1 1; 1 0 1; 1 0 0]
    d = [f(x[:,k]+GF16.(i.==(1:3)))+y[k] for i in 1:3,k in 1:3]
    run() = finish38(f,3,Xoshiro(1),a,x,y,d,seen,trues(3))
    @test run().reused==3
    @test run().certificate==4
    d[2,3] += one(GF16)
    bad = run()
    @test bad.fallback>0 && canonical26(bad.tree)==canonical26(a)
    seen[:,2:3] .= false
    r = finish38(f,3,Xoshiro(1),a,x,y,d,seen,Bool[1,0,0])
    @test r.reused==0 && r.certificate==7
end
