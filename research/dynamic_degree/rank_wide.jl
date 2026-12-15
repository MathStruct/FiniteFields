# J11 / ADR-0006: the R1 rank-encoding data (research/nimber_closure/rank_encoding.jl) for degrees
# n > 128, with ranks as BigInt instead of UInt128. Same algorithm and output format (n_<n>.txt:
# n, g, low, C, embed m), readable by FiniteFieldArithmetic.load_nim_degree!. Primes <= 127 only;
# prime powers above 128 use chi_{u^k}^u = chi_{u^(k-1)} (DiMuro, Theorem 3.1), as in timing.jl.
#
# Checks done here for each n: b_0 = 1; the minimal polynomial of g has degree n (powers of g are
# independent); every inclusion is computed from the canonical bases, so it is a ring
# homomorphism by construction (tested in the package: test/dynnim.jl). Not checked: rank = ordinal
# position by brute force (impossible at this size); order preservation above 128 rests on the
# R2 proof, which covers every finite subfield.
#
# Run: nix develop .#julia -c julia --project=julia/FiniteFieldArithmetic.jl research/dynamic_degree/rank_wide.jl OUTDIR n1 n2 ...
const DIR = joinpath(@__DIR__, "..", "nimber_closure")
src = read(joinpath(DIR, "rank_encoding.jl"), String)
src = src[1:first(findfirst("ns = isempty(ARGS)", src))-1]
src = replace(src, "include(joinpath(@__DIR__, \"On2.jl\"))" => "include(\"$(DIR)/On2.jl\")",
                   "include(joinpath(@__DIR__, \"data\", \"relations.jl\"))" => "include(\"$(DIR)/data/relations.jl\")")
include_string(Main, src)
for (r, u) in ((243, 3), (729, 3), (625, 5), (343, 7))
    RELATIONS[r] = (u, [r ÷ u], 0)
end

function rankof_w(T, basis, x)
    k = big(0)
    y = copy(x)
    for (i, (p, b)) in enumerate(basis)
        if digit(T, x, p)
            k |= big(1) << (i - 1)
            y = y .+ b
        end
    end
    all(iszero, y) || error("element not in the subfield")
    k
end
element_of_w(T, basis, k::BigInt) = (x = element(T); for i in 0:(length(basis) - 1)
    isodd(k >> i) && (x = x .+ basis[i + 1][2]); end; x)

function solve_w(C, v, n)
    piv = Dict{Int, Tuple{BigInt, BigInt}}()
    top(b) = ndigits(b; base = 2) - 1
    for i in 1:n
        r, c = C[i], big(1) << (i - 1)
        while !iszero(r) && haskey(piv, top(r))
            pr, pc = piv[top(r)]; r ⊻= pr; c ⊻= pc
        end
        iszero(r) && error("powers of g are dependent: degree < n")
        piv[top(r)] = (r, c)
    end
    c = big(0)
    while !iszero(v)
        haskey(piv, top(v)) || error("not in the span")
        pr, pc = piv[top(v)]; v ⊻= pr; c ⊻= pc
    end
    c
end

function compute_w(n; verbose = true)
    t0 = time()
    a, odd = parts(n)
    B = base_for(n)
    T = build_tower(B, odd)
    cache = Dict()
    rng = Xoshiro(n)
    pbases = Vector{Vector{Vector{B}}}()
    push!(pbases, [scalar_element(T, one(UInt128) << b) for b in 0:(a - 1)])
    for r in odd
        F1 = frob1(T)
        while true
            y = [rand(rng, B) for _ in 1:T.S]
            θ = trace_to(T, y, r, cache)
            conj = [θ]
            for _ in 2:r
                push!(conj, apply(T, F1, conj[end]))
            end
            apply(T, F1, conj[end]) == θ || error("θ is not in GF(2^$r)")
            try
                rref(T, conj); push!(pbases, conj); break
            catch
            end
        end
    end
    span = [scalar_element(T, 1)]
    for pb in pbases
        span = [length(pb) == 1 ? s : (pb === pbases[1] ? s .* Ref(p[1]) : mul(T, s, p)) for s in span for p in pb]
    end
    length(span) == n || error("spanning set has $(length(span)) elements, not $n")
    basis = rref(T, span)
    rankof_w(T, basis, scalar_element(T, 1)) == 1 || error("b_0 ≠ 1")
    g, gk = nothing, big(0)
    n == 1 && ((g, gk) = (scalar_element(T, 1), big(1)))
    cands = n == 1 ? BigInt[] : vcat([big(1) << j for j in 1:(n - 1)], [(big(1) << (n - 1)) + i for i in 1:1000])
    for k in cands
        x = element_of_w(T, basis, k)
        if field_degree(T, x, cache) % n == 0
            g, gk = x, k
            break
        end
    end
    g === nothing && error("no generator found")
    Mg = [rankof_w(T, basis, mul(T, g, b)) for (_, b) in basis]
    matvec(M, v) = (r = big(0); for i in 0:(n - 1); isodd(v >> i) && (r ⊻= M[i + 1]); end; r)
    C = BigInt[1]
    for _ in 2:n
        push!(C, matvec(Mg, C[end]))
    end
    low = solve_w(C, matvec(Mg, C[end]), n)
    verbose && @printf("n = %4d  tower %-28s base GF(2^%d)  tower degree %8d  %.1fs\n", n,
                       join(("χ$(g.r)" for g in T.gens), ","), degree(B), tower_degree(T), time() - t0)
    (; n, T, basis, gk, low, C)
end

outdir = ARGS[1]
mkpath(outdir)
for n in parse.(Int, ARGS[2:end])
    R = compute_w(n)
    open(joinpath(outdir, "nim_$n.txt"), "w") do io
        println(io, "n\t$n")
        println(io, "g\t$(R.gk)")
        println(io, "low\t$(R.low)")
        println(io, "C\t", join(R.C, ","))
        for m in 1:(n - 1)
            n % m == 0 || continue
            Rm = compute_w(m; verbose = false)
            println(io, "embed $m\t", join([rankof_w(R.T, R.basis, lift(Rm.T, R.T, b)) for (_, b) in Rm.basis], ","))
        end
    end
    println("  wrote nim_$n.txt")
    flush(stdout)
end
