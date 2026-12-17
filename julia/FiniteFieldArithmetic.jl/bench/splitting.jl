# J14: subfield splittings and the transverse gate against x * x and inversion; the cost of
# building a SubfieldSplitting. Recorded in src/splitting.md.
# Run: julia --project=julia/FiniteFieldArithmetic.jl/bench julia/FiniteFieldArithmetic.jl/bench/splitting.jl
using FiniteFieldArithmetic, BenchmarkTools, Random

const L = 4096

ns(t) = round(t / L * 1e9; digits = 1)

const CASES = Any[(GF256, 4), (nim_field(6), 2), (nim_field(6), 3), (nim_field(12), 4),
                  (conway_field(12), 3), (GF2_64, 8), (GF2_128, 16), (GF2_128_GHASH, 64)]

# A function barrier per field (see bench/traceform.jl): `F` is a constant inside.
function row(::Type{F}, d) where {F}
    rng = Xoshiro(1)
    a = [iszero(x) ? one(F) : x for x in rand(rng, F, L)]     # nonzero, for inv
    c = similar(a)
    S = SubfieldSplitting(F, d)
    e = Vector{Tuple{F, F}}(undef, L)
    w = Vector{Int}(undef, L)
    build = @belapsed SubfieldSplitting($F, $d)
    return S.kind, [@belapsed($c .= $a .* $a),
                    @belapsed($c .= inv.($a)),
                    @belapsed($e .= split_subfield.(Ref($S), $a)),
                    @belapsed($w .= transverse_weight.(Ref($S), $a)),
                    @belapsed($c .= transverse_gate.(Ref($S), $a))], build
end

name(F) = F === GF2_128_GHASH ? "GF2_128_GHASH" : F <: PolyElement ? "conway_field($(degree(F)))" :
          F <: Nim ? "nim_field($(degree(F)))" : string(F)

println("Julia ", VERSION, ", ", Sys.CPU_NAME, "; ns per element over $L elements (throughput); build in µs")
println(rpad("F, d", 22), rpad("kind", 12), rpad("x * x", 9), rpad("inv", 9), rpad("split", 9),
        rpad("weight", 9), rpad("gate", 9), "build")
for (F, d) in CASES
    kind, t, b = row(F, d)
    println(rpad("$(name(F)), $d", 22), rpad(string(kind), 12), join(rpad.(ns.(t), 9)),
            round(b * 1e6; digits = 1))
end
