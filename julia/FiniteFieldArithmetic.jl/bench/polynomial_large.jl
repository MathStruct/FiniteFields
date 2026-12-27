# Run before and after J16b with julia --project=bench bench/polynomial_large.jl
using FiniteFieldArithmetic, BenchmarkTools, Random, Profile

println(VERSION, " ", Sys.CPU_NAME)
println("field degree product_us divrem_us gcd_us product_bytes")
for F in (GF2_64, GF2_128), d in (128, 192, 256, 384, 512, 1024)
    rng = Xoshiro(1602)
    a, b = (FieldPoly(rand(rng, F, d + 1)) for _ in 1:2)
    c = FieldPoly(rand(rng, F, 2d + 1))
    m = @benchmark $a * $b seconds=0.25
    t = @belapsed divrem($c, $b) seconds=0.25
    g = @belapsed gcd($a, $b) seconds=0.25
    println(F, " ", d, " ", minimum(m).time / 1000, " ", t * 1e6, " ", g * 1e6, " ", m.memory)
    if d == 1024
        Profile.clear()
        @profile for _ in 1:16
            a * b
            divrem(c, b)
        end
        Profile.print(format=:flat, mincount=5)
    end
end
