using Test
include("bench_r64.jl")
for seed in 6301:6306
    @test count(rep->first(order64(seed,rep))==37,1:4)==2
    for rep in 1:4
        @test first(order64(seed,rep)) == (iseven(seed+rep) ? 37 : 63)
        @test sort(collect(order64(seed,rep))) == [37,63]
    end
end
for k in (0,8), v in (37,63)
    a = teacher45(Xoshiro(6301),128,k)
    m = measure64(v,a,128,6301)
    @test iszero(m.fallback) == (k==0)
    @test m.seconds > 0 && m.bytes > 0
end
