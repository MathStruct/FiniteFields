# J15: the Möbius transform (butterfly) and the algebraic degree of inversion, by field size.
# Recorded in src/anf.md.
# Run: julia --project=julia/FiniteFieldArithmetic.jl/bench julia/FiniteFieldArithmetic.jl/bench/anf.jl
using FiniteFieldArithmetic, BenchmarkTools, Random

inversion(x) = iszero(x) ? x : inv(x)

function row(::Type{F}) where {F}
    n = degree(F)
    v = rand(Xoshiro(1), FiniteFieldArithmetic.storagetype(F), 1 << n)
    w = similar(v)
    t_bfly = @belapsed anf!(copyto!($w, $v))
    t_deg = @belapsed algebraic_degree(inversion, $F)
    return n, t_bfly, t_deg
end

println("Julia ", VERSION, ", ", Sys.CPU_NAME)
println(rpad("F", 16), rpad("n", 4), rpad("anf! (µs)", 12), rpad("ns/(n 2^(n-1))", 16), "algebraic_degree(inv) (µs)")
for F in (GF256, nim_field(10), nim_field(12), GF2_16, nim_field(18), nim_field(20))
    n, a, b = row(F)
    println(rpad(string(F), 16), rpad(n, 4), rpad(round(a * 1e6; digits = 1), 12),
            rpad(round(a / (n * 2.0^(n - 1)) * 1e9; digits = 2), 16), round(b * 1e6; digits = 1))
end
