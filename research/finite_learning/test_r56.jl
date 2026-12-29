using Test
include("bench_r56.jl")

@testset "R56 paired measurements" begin
    for seed in 5601:5606
        orders = [order56(256,seed,r) for r in 1:3]
        for pos in 1:3
            @test sort([o[pos] for o in orders])==[16,64,256]
        end
    end
    for k in (4,8)
        a = teacher45(Xoshiro(5601),128,k)
        for cap in (16,64,128)
            rng = Xoshiro(15601)
            rand(rng,E24[2:end],128,24)
            calls = Ref(0)
            b = learn54(x->(calls[]+=1; eval26(a,x)),128,rng,cap)
            m = measure56(a,128,5601,cap)
            @test calls[]==m.calls==b.calls
            @test m.full==b.full
            @test m.seconds>=m.gc_seconds>=0 && m.bytes>0
        end
    end
end
