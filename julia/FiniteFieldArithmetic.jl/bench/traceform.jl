# J12: trace and norm against their definitions (k - 1 Frobenius powers by squaring, added or
# multiplied), and the norm against one product and one inverse. Recorded in src/traceform.md.
# Run: julia --project=julia/FiniteFieldArithmetic.jl/bench julia/FiniteFieldArithmetic.jl/bench/traceform.jl
using FiniteFieldArithmetic, BenchmarkTools, Random

const L = 4096

function naive(op, x::F, d) where {F}
    y, s = x, x
    for _ in 2:(degree(F) ÷ d)
        for _ in 1:d
            y = y * y
        end
        s = op(s, y)
    end
    return s
end

ns(t) = round(t / L * 1e9; digits = 1)

const PAIRS = Any[(GF2, GF256), (GF16, GF256), (GF2, GF2_16), (GF16, GF2_16), (GF2, GF2_64),
                  (GF16, GF2_64), (GF256, GF2_64), (GF2, GF2_128), (GF16, GF2_128), (GF2_64, GF2_128),
                  (GF2, nim_field(12)), (GF16, nim_field(12)), (nim_field(3), nim_field(12)),
                  (conway_field(2), conway_field(64)), (conway_field(8), conway_field(64)),
                  (GF2, GF2_128_GHASH)]

# A function barrier per pair: with `E` a plain `DataType` value in the global loop, the broadcast
# `field_trace.(E, a)` dispatches dynamically per element (about 3 µs, measured 2026-12-17).
function row(::Type{E}, ::Type{F}) where {E, F}
    rng = Xoshiro(1)
    a = [x for x in rand(rng, F, 2L) if !iszero(x)][1:L]
    b = rand(rng, F, L)
    tr = Vector{E}(undef, L)
    c = similar(a)
    d = degree(E)
    return [@belapsed($tr .= field_trace.($E, $a)),
            @belapsed($c .= naive.(+, $a, $d)),
            @belapsed($tr .= field_norm.($E, $a)),
            @belapsed($c .= naive.(*, $a, $d)),
            @belapsed($c .= $a .* $b),
            @belapsed($c .= inv.($a))]
end

name(F) = F === GF2_128_GHASH ? "GF2_128_GHASH" : F <: PolyElement ? "conway_field($(degree(F)))" : F <: Nim ? "nim_field($(degree(F)))" : string(F)

println("Julia ", VERSION, ", ", Sys.CPU_NAME, "; ns per element over $L elements (throughput)")
println(rpad("E ⊂ F", 36), rpad("trace", 10), rpad("naive Tr", 10), rpad("norm", 10), rpad("naive N", 10),
        rpad("x * y", 10), "inv")
for (E, F) in PAIRS
    println(rpad("$(name(E)) ⊂ $(name(F))", 36), join(rpad.(ns.(row(E, F)), 10)))
end
