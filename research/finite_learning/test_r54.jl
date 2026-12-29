using Test
include("r54_experiment.jl")

@testset "Partial rows preserve R52 moves" begin
    early = saved = rebuilds = 0
    for seed in 1:10
        a = teacher45(Xoshiro(seed),256,8)
        oracle = x->eval26(a,x)
        function retarget(f,x,A,r,S)
            seen = Set{Tuple{Int,Int}}()
            z = copy(x)
            function checked(y)
                i,j = findall(y .!= z)
                @assert !((i,j) in seen)
                push!(seen,(i,j))
                f(y)
            end
            t,h = zeros(Int,16),zeros(Int,16)
            stops = Ref(0)
            full = retarget54(checked,x,A,r,S,t,h,stops)
            bt,bh = zero(t),zero(h)
            @test full==retarget52(oracle,z,A,r,S,bt,bh)
            @test (x,t,h)==(z,bt,bh)
            m = length(A)
            expected = binomial(m,2)-(full ? 0 : binomial(m-1-sum(t),2))
            @test length(seen)<=expected
            full && @test length(seen)==expected
            early += stops[]
            saved += expected-length(seen)
            rebuilds += full && stops[]>0
        end
        res = search33(oracle,256,Xoshiro(seed+10000),compare49,retarget)
        @test canonical26(res.tree)==canonical26(a)
    end
    @test early>0 && saved>0 && rebuilds>0
end
