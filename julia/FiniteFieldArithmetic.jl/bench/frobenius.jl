# J13: the Frobenius x ↦ x^(2^k) (one byte table per set bit of k) against k squarings, and the
# syndrome weight w_H(x^(2^d) + x). Recorded in src/frobenius.md.
# Run: julia --project=julia/FiniteFieldArithmetic.jl/bench julia/FiniteFieldArithmetic.jl/bench/frobenius.jl
using FiniteFieldArithmetic, BenchmarkTools, Random

const L = 4096

squarings(x, k) = (for _ in 1:k; x = x * x; end; x)

ns(t) = round(t / L * 1e9; digits = 1)

const FIELDS = Any[GF256, GF2_16, GF2_32, GF2_64, GF2_128, nim_field(12), nim_field(127),
                   conway_field(12), conway_field(64), GF256_AES, GF2_128_GHASH]

# A function barrier per field (see bench/traceform.jl): `F` is a constant inside.
function row(::Type{F}) where {F}
    rng = Xoshiro(1)
    a = rand(rng, F, L)
    c = similar(a)
    w = Vector{Int}(undef, L)
    n = degree(F)
    h, m = n ÷ 2, n - 1
    return [@belapsed($c .= $a .* $a),
            @belapsed($c .= frobenius.($a, 1)),
            @belapsed($c .= frobenius.($a, $h)),
            @belapsed($c .= squarings.($a, $h)),
            @belapsed($c .= frobenius.($a, $m)),
            @belapsed($c .= squarings.($a, $m)),
            @belapsed($w .= syndrome_weight.($a, 1))]
end

function dynrow(n)
    rng = Xoshiro(1)
    a = DynNim.(rand(rng, nim_field(n), L))
    c = similar(a)
    w = Vector{Int}(undef, L)
    h = n ÷ 2
    return [@belapsed($c .= $a .* $a),
            @belapsed($c .= frobenius.($a, 1)),
            @belapsed($c .= frobenius.($a, $h)),
            @belapsed($c .= squarings.($a, $h)),
            @belapsed($c .= frobenius.($a, $(n - 1))),
            @belapsed($c .= squarings.($a, $(n - 1))),
            @belapsed($w .= syndrome_weight.($a, 1))]
end

name(F) = F === GF2_128_GHASH ? "GF2_128_GHASH" : F === GF256_AES ? "GF256_AES" :
          F <: PolyElement ? "conway_field($(degree(F)))" : F <: Nim ? "nim_field($(degree(F)))" : string(F)

println("Julia ", VERSION, ", ", Sys.CPU_NAME, "; ns per element over $L elements (throughput)")
println(rpad("F", 18), rpad("x * x", 10), rpad("σ^1", 10), rpad("σ^(n/2)", 10), rpad("sq n/2", 10),
        rpad("σ^(n-1)", 10), rpad("sq n-1", 10), "w(φ_1)")
for F in FIELDS
    println(rpad(name(F), 18), join(rpad.(ns.(row(F)), 10)))
end
for n in (12, 64, 128)
    println(rpad("DynNim($n)", 18), join(rpad.(ns.(dynrow(n)), 10)))
end
