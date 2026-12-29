using Test
include("r52_experiment.jl")

@testset "Several second pivots" begin
    @test_throws ArgumentError learn52(identity,2,Xoshiro(1),0)
    for n in (4,32,64,128), seed in 1:5
        a = teacher45(Xoshiro(seed),n,8)
        f = x->eval26(a,x)
        base = learn51(f,n,Xoshiro(seed))
        for cap in (1,4,16)
            r = learn52(f,n,Xoshiro(seed),cap)
            @test canonical26(r.tree)==canonical26(a)
            @test all(r.hits .<= r.tries)
            @test issorted(r.tries;rev=true)
            @test sum(r.hits)+r.full<=r.retargets
            if cap==1
                @test (r.calls,r.pair_calls,r.full,only(r.hits),only(r.tries))==
                      (base.calls,base.pair_calls,base.full,base.two,base.attempts)
            end
        end
    end
end

@testset "One query per unordered pair" begin
    rebuilds = late = 0
    for seed in 1:10
        a = teacher45(Xoshiro(seed),256,8)
        oracle = x->eval26(a,x)
        function retarget(f,x,A,r,S)
            seen = Set{Tuple{Int,Int}}()
            before = copy(x)
            function checked(y)
                i,j = findall(y .!= before)
                @assert !((i,j) in seen)
                push!(seen,(i,j))
                f(y)
            end
            tries = zeros(Int,16)
            hits = zero(tries)
            full = retarget52(checked,x,A,r,S,tries,hits)
            m = length(A)
            q = 1+sum(tries)
            @test length(seen)==binomial(m,2)-(full ? 0 : binomial(m-q,2))
            if full
                z = copy(before)
                recover33(oracle,z,A,r,S)
                @test z==x
                rebuilds += 1
            end
            late += sum(hits[5:end])
            @test all(!iszero,record33(oracle,x,A)[2:end])
        end
        res = search33(oracle,256,Xoshiro(seed+10000),compare49,retarget)
        @test canonical26(res.tree)==canonical26(a)
    end
    @test rebuilds>0 && late>0
end
