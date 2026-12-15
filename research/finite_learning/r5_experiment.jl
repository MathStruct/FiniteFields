# R5: the subfield-lattice prior (Backlog R5; note vault/Research/Learning as decoding.md,
# "The subfield lattice as an Occam ordering"). Fields GF(2^12) = nim_field(12) (divisors 1, 2, 3,
# 4, 6, 12) and GF(2^16) (1, 2, 4, 8, 16), subfields and inclusions those of On_2 (through DynNim).
#
# A. Polynomials. Target f : GF(2^n)^k -> GF(2^n) of degree <= 2 whose N coefficients are uniform
#    in GF(2^d) for a d | n the learner is not told. Learners: `fixed` (Gaussian elimination over
#    GF(2^n), the class H_n; free variables 0), `fixed_unique` (the same, accepted only when the
#    solution is unique), `oracle` (told d: H_d), `srm` (H_d by increasing d, first consistent
#    class), `srm_unique` (first class whose solution is consistent and unique).
#    Counting prediction: H_d is identified from about d N / n samples (n bits per sample against
#    d N unknown bits), H_n from N; the gain is the factor n/d of the bound (log|H_d| = d N).
# B. F_{2^d}-linear maps L(x) = Σ_l a_l x^(2^(d l)), a_l uniform in GF(2^n). Learners: `fixed` (all
#    F_2-linear maps, d = 1: n unknowns; free variables 0), `fixed_unique`, `oracle`, `srm` and `srm_unique` (classes by size
#    2^(n·n/d), largest d first). Prediction: about n/d samples against n, a factor d.
#
# Output: results/r5_rates.csv (success counts per sample size), results/r5_summary.md.
# Success: the hypothesis equals the target as a function (coefficients compared after mapping to
# the fixed class's representation). Metric per configuration and learner: success rate at each
# sample size m; m50, m90 = the smallest m with rate >= 0.5, 0.9.
# Run:  nix develop .#julia -c julia --project=research/finite_learning \
#           research/finite_learning/r5_experiment.jl [--quick]
using FiniteFieldArithmetic, Random, Printf
include(joinpath(@__DIR__, "FiniteLearning.jl"))
include(joinpath(@__DIR__, "SubfieldLattice.jl"))
using .FiniteLearning, .SubfieldLattice

const QUICK = "--quick" in ARGS
const SEEDS = QUICK ? 5 : 40
const KS = QUICK ? ((2, 2),) : ((2, 2), (3, 2), (4, 2))
const FIELDS = (nim_field(12), GF2_16)
const OUT = joinpath(@__DIR__, "results")

function poly_runs!(rows, ::Type{F}, k, r, d, seed) where {F}
    n = degree(F)
    rng = Xoshiro(hash((n, k, r, d, seed)))
    mons = monomials(k, r)
    N = length(mons)
    c = random_over(rng, F, d, N)
    Xall = rand(rng, F, N + 4, k)
    ds = divisors_of(n)
    for m in 1:(N + 4)
        V = features(Xall[1:m, :], mons)
        y = V * c
        cf, rf = field_solve(V, y)
        cfu = rf == N ? cf : nothing
        co, _ = subfield_solve(V, y, d)
        d1, c1 = srm(V, y, ds)
        d2, c2 = srm(V, y, ds; unique = true)
        for (name, ĉ, dh) in (("fixed", cf, n), ("fixed_unique", cfu, n), ("oracle", co, d), ("srm", c1, d1),
                              ("srm_unique", c2, d2))
            push!(rows, ("A", n, k, r, N, d, seed, m, name, ĉ == c, dh))
        end
    end
end

# coefficients of x^(2^i), i = 0 … n-1, of an F_{2^d}-linear map with coefficients a
function as_bitlinear(a::AbstractVector{F}, d::Int) where {F}
    n = degree(F)
    v = fill(zero(F), n)
    for l in 0:(length(a) - 1)
        v[d * l + 1] = a[l + 1]
    end
    return v
end

function lin_runs!(rows, ::Type{F}, d, seed) where {F}
    n = degree(F)
    rng = Xoshiro(hash((n, d, seed, :lin)))
    a = rand(rng, F, n ÷ d)
    target = as_bitlinear(a, d)
    xall = rand(rng, F, n + 8)
    ds = divisors_of(n)
    for m in 1:(n + 8)
        x = xall[1:m]
        y = linearized_eval(a, d, x)
        af, rf = linearized_solve(x, y, 1)
        afu = rf == n ? af : nothing
        ao, _ = linearized_solve(x, y, d)
        d1, a1 = linearized_srm(x, y, ds)
        d2, a2 = linearized_srm(x, y, ds; unique = true)
        for (name, â, dh) in (("fixed", af, 1), ("fixed_unique", afu, 1), ("oracle", ao, d), ("srm", a1, d1),
                              ("srm_unique", a2, d2))
            ok = â !== nothing && as_bitlinear(â, dh) == target
            push!(rows, ("B", n, 1, 1, n, d, seed, m, name, ok, dh))
        end
    end
end

function summarize(rows)
    keyf(r) = (r[1], r[2], r[3], r[4], r[5], r[6], r[9])
    groups = Dict{Any, Vector{Any}}()
    for r in rows
        push!(get!(groups, keyf(r), Any[]), r)
    end
    out = []
    for (key, rs) in groups
        ms = sort(unique(r[8] for r in rs))
        rate(m) = count(r -> r[8] == m && r[10], rs) / count(r -> r[8] == m, rs)
        m50 = something(findfirst(m -> rate(m) >= 0.5, ms), 0)
        m90 = something(findfirst(m -> rate(m) >= 0.9, ms), 0)
        m50 = m50 == 0 ? -1 : ms[m50]
        m90 = m90 == 0 ? -1 : ms[m90]
        # how SRM fails below the threshold: it returns a consistent class other than the target's
        wrong_small = count(r -> !r[10] && r[11] != 0 && r[11] != r[6], rs)
        push!(out, (key..., m50, m90, wrong_small, length(rs)))
    end
    order = Dict("fixed" => 1, "fixed_unique" => 2, "oracle" => 3, "srm" => 4, "srm_unique" => 5)
    sort!(out; by = t -> (t[1], t[2], t[5], t[6], order[t[7]]))
    return out
end

function main()
    mkpath(OUT)
    rows = Any[]
    t0 = time()
    for F in FIELDS
        n = degree(F)
        for (k, r) in KS, d in divisors_of(n), seed in 1:SEEDS
            poly_runs!(rows, F, k, r, d, seed)
        end
        for d in divisors_of(n), seed in 1:SEEDS
            lin_runs!(rows, F, d, seed)
        end
        @printf("n = %d done, %.0f s\n", n, time() - t0)
    end
    suffix = QUICK ? "_quick" : ""
    # per configuration, learner and sample size: successes, runs, runs where SRM returned another class
    counts = Dict{Any, Vector{Int}}()
    for r in rows
        c = get!(counts, (r[1:6]..., r[9], r[8]), [0, 0, 0])
        c[1] += r[10]; c[2] += 1; c[3] += !r[10] && r[11] != 0 && r[11] != r[6]
    end
    open(joinpath(OUT, "r5_rates$suffix.csv"), "w") do io
        println(io, "exp,n,k,r,N,d,learner,m,successes,runs,srm_other_class")
        for key in sort(collect(keys(counts)); by = k -> (k[1], k[2], k[3], k[5], k[6], k[7], k[8]))
            println(io, join((key..., counts[key]...), ","))
        end
    end
    S = summarize(rows)
    open(joinpath(OUT, "r5_summary$suffix.md"), "w") do io
        println(io, "# R5 summary ($(SEEDS) seeds per configuration; m50/m90: smallest m with success rate ≥ 0.5/0.9)\n")
        println(io, "Prediction A: oracle and srm_unique m ≈ ⌈dN/n⌉, fixed m ≈ N. Prediction B: oracle m ≈ n/d, fixed m ≈ n.\n")
        println(io, "| exp | n | k | r | N | d | learner | m50 | m90 | predicted | SRM: wrong class returned (runs) |")
        println(io, "|---|---|---|---|---|---|---|---|---|---|---|")
        for t in S
            exp, n, k, r, N, d, name, m50, m90, ws, _ = t
            pred = exp == "A" ? (startswith(name, "fixed") ? N : cld(d * N, n)) : (startswith(name, "fixed") ? n : n ÷ d)
            wcol = startswith(name, "srm") ? string(ws) : "–"
            println(io, "| $exp | $n | $k | $r | $N | $d | $name | $m50 | $m90 | $pred | $wcol |")
        end
    end
    @printf("wrote %d rows, %.0f s\n", length(rows), time() - t0)
end

main()
