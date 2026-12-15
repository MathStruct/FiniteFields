# ADR-0006: times the R1 precomputation steps (rank_encoding.jl) for degrees n > 128: tower,
# part bases, spanning set, reduced echelon basis, n tower products. Primes <= 127 only; prime
# powers above 128 use chi_{u^k}^u = chi_{u^(k-1)} (DiMuro, Theorem 3.1). Not timed: the generator
# search, the matrix of g and the embeddings, which need ranks wider than UInt128.
# Run: nix develop .#julia -c julia --project=julia/FiniteFieldArithmetic.jl research/dynamic_degree/timing.jl 130 1155 ...
const DIR = joinpath(@__DIR__, "..", "nimber_closure")
const RE = joinpath(DIR, "rank_encoding.jl")
src = read(RE, String)
src = src[1:first(findfirst("ns = isempty(ARGS)", src))-1]
src = replace(src, "include(joinpath(@__DIR__, \"On2.jl\"))" => "include(\"$(DIR)/On2.jl\")",
                   "include(joinpath(@__DIR__, \"data\", \"relations.jl\"))" => "include(\"$(DIR)/data/relations.jl\")")
include_string(Main, src)
for (r, u) in ((243, 3), (729, 3), (625, 5), (343, 7))
    RELATIONS[r] = (u, [r ÷ u], 0)
end
function steps(n)
    t = Float64[]; t0 = time()
    a, odd = parts(n); B = base_for(n); T = build_tower(B, odd); cache = Dict(); rng = Xoshiro(n)
    pbases = Vector{Vector{Vector{B}}}()
    push!(pbases, [scalar_element(T, one(UInt128) << b) for b in 0:(a - 1)])
    for r in odd
        F1 = frob1(T)
        while true
            y = [rand(rng, B) for _ in 1:T.S]
            θ = trace_to(T, y, r, cache)
            conj = [θ]; for _ in 2:r; push!(conj, apply(T, F1, conj[end])); end
            try; rref(T, conj); push!(pbases, conj); break; catch; end
        end
    end
    push!(t, time() - t0)
    span = [scalar_element(T, 1)]
    for pb in pbases
        span = [length(pb) == 1 ? s : (pb === pbases[1] ? s .* Ref(p[1]) : mul(T, s, p)) for s in span for p in pb]
    end
    push!(t, time() - t0 - sum(t))
    basis = rref(T, span)
    push!(t, time() - t0 - sum(t))
    # n products by one element (the cost of the matrix of multiplication by g)
    g = basis[end][2]
    for (_, b) in basis; mul(T, g, b); end
    push!(t, time() - t0 - sum(t))
    @printf("n = %5d  D = %8d  bases %.2fs  span %.2fs  rref %.2fs  n products %.2fs  total %.1fs\n",
            n, tower_degree(T), t..., time() - t0)
    flush(stdout)
end
steps(15)  # compile
for n in parse.(Int, ARGS); steps(n); end
