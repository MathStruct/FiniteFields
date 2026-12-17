# J16: FieldPoly products, division with remainder and gcd, by field and degree. Recorded in
# src/polynomial.md.
# Run: julia --project=julia/FiniteFieldArithmetic.jl/bench julia/FiniteFieldArithmetic.jl/bench/polynomial.jl
using FiniteFieldArithmetic, BenchmarkTools, Random

function exact(rng, F, d)
    c = [rand(rng, F) for _ in 0:d]
    while iszero(c[end])
        c[end] = rand(rng, F)
    end
    return FieldPoly(c)
end

println("Julia ", VERSION, ", ", Sys.CPU_NAME)
println(rpad("F", 34), rpad("d", 6), rpad("a*b (µs)", 12), rpad("divrem(2d, d) (µs)", 20),
        rpad("gcd (µs)", 12), rpad("gcd ns/d²", 12), "gcdx (µs)")
for F in (GF2, GF256, GF2_16, GF2_64, GF2_128, nim_field(12), conway_field(13)), d in (8, 32, 128)
    rng = Xoshiro(16)
    a, b = exact(rng, F, d), exact(rng, F, d)        # random: almost always coprime, a full Euclid
    c = exact(rng, F, 2d)
    t_mul = @belapsed $a * $b
    t_div = @belapsed divrem($c, $a)
    t_gcd = @belapsed gcd($a, $b)
    t_gcdx = d <= 32 ? @belapsed(gcdx($a, $b)) : NaN
    r(t) = round(t * 1e6; digits = 2)
    println(rpad(string(F), 34), rpad(d, 6), rpad(r(t_mul), 12), rpad(r(t_div), 20),
            rpad(r(t_gcd), 12), rpad(round(t_gcd / d^2 * 1e9; digits = 2), 12), r(t_gcdx))
end
