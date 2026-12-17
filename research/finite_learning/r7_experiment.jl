# R7: graded additive distances vs. inversion scrambling (backlog R7). Exhaustive over
# n ∈ {6, 8, 12}, every d | n, the rank-encoded fields of On_2 and Conway fields as contrast.
# Writes results/r7_correlations.csv and results/r7_summary.md.
# Run: nix develop .#julia -c julia --project=research/finite_learning research/finite_learning/r7_experiment.jl
using FiniteFieldArithmetic, Random, Printf, Statistics
using FiniteFieldArithmetic: bits, unsafe_frombits
include(joinpath(@__DIR__, "GradedDistance.jl"))
using .GradedDistance

const SAMPLES = 20
const FIELDS = (nim_field(6), GF256, nim_field(12), conway_field(6), conway_field(8), conway_field(12))
rep(F) = F <: PolyElement ? "conway" : "rank"
divs(n) = [d for d in 1:n if n % d == 0]
safeinv(x) = iszero(x) ? x : inv(x)

struct Row
    field::String; rep::String; n::Int; d::Int; map::String; samples::Int
    corr::Vector{Float64}; formula_dev::Float64; maxstep::Int; meanstep::Float64
end

function measure(F, d, name, maps; formula = nothing)
    n = degree(F)
    xs = field_elements(F)
    cs = Float64[]; dev = 0.0; ms = 0; mean_s = 0.0
    for T in maps
        g = [syndrome_weight(T(x), d) for x in xs]
        c = neighbour_correlation(g, n)
        push!(cs, c)
        formula === nothing || (dev = max(dev, abs(c - formula(T))))
        st = flip_steps(g, n)
        ms = max(ms, maximum(st)); mean_s += mean(st) / length(maps)
    end
    return Row(string(F), rep(F), n, d, name, length(maps), cs, formula === nothing ? NaN : dev, ms, mean_s)
end

function rows_for(rng, F, d)
    n = degree(F); S = storage_type(F)
    xs = field_elements(F)
    E = [x for x in subfield_members(F, d) if !iszero(x)]
    Fx = xs[2:end]
    id = BitAffine(S[S(1) << i for i in 0:(n - 1)], zero(S))
    affs = [random_bitaffine(rng, S, n) for _ in 1:SAMPLES]
    exact = A -> affine_correlation(F, d, A)
    eaff = [(a = rand(rng, E); b = rand(rng, xs); x -> a * x + b) for _ in 1:SAMPLES]
    faff = [(a = rand(rng, Fx); b = rand(rng, xs); x -> a * x + b) for _ in 1:SAMPLES]
    perms = [(p = shuffle(rng, xs); x -> p[bits(x) + 1]) for _ in 1:SAMPLES]
    return [
        measure(F, d, "identity", [id]; formula = exact),
        measure(F, d, "E-affine a*x+b, a in E", eaff),
        measure(F, d, "F-affine a*x+b, a in F", faff),
        measure(F, d, "F2-affine Lx+b", affs; formula = exact),
        measure(F, d, "inversion", [safeinv]),
        measure(F, d, "inversion of F2-affine", [x -> safeinv(A(x)) for A in affs]),
        measure(F, d, "random permutation", perms),
    ]
end

fmt(x) = isnan(x) ? "–" : @sprintf("%.3f", x)

function main()
    rng = Xoshiro(2026_12_17)
    t0 = time()
    rows = Row[]
    profiles = String[]
    for F in FIELDS, d in divs(degree(F))
        n = degree(F)
        vals, step = weight_profile(F, d)
        cls = image_classes(F, d)
        supp = sum(length, cls; init = 0)
        gaps = setdiff(0:last(vals), vals)
        push!(profiles, "| $(F) | $(rep(F)) | $n | $d | $(n - d) | $(first(vals))–$(last(vals)) | " *
                        "$(isempty(gaps) ? "none" : join(gaps, ", ")) | $supp | " *
                        "$(count(c -> length(c) > 1, cls)) | $step |")
        d == n && continue
        append!(rows, rows_for(rng, F, d))
    end
    # level distance (nimber high-bit length) on GF256 against inversion
    ldist = String[]
    xs = field_elements(GF256)
    for j in 0:2
        g1 = [level_distance(x, j) for x in xs]
        g2 = [level_distance(safeinv(x), j) for x in xs]
        push!(ldist, "| $j | $(2^j) | $(fmt(neighbour_correlation(g1, 8))) | $(maximum(flip_steps(g1, 8))) | " *
                     "$(fmt(neighbour_correlation(g2, 8))) | $(maximum(flip_steps(g2, 8))) |")
    end
    elapsed = time() - t0

    mkpath(joinpath(@__DIR__, "results"))
    open(joinpath(@__DIR__, "results", "r7_correlations.csv"), "w") do io
        println(io, "field,rep,n,d,map,samples,corr_mean,corr_sd,corr_min,corr_max,formula_maxdev,maxstep,meanstep")
        for r in rows
            c = r.corr
            sd = length(c) > 1 ? std(c) : 0.0
            println(io, join((r.field, r.rep, r.n, r.d, "\"$(r.map)\"", r.samples, mean(c), sd,
                              minimum(c), maximum(c), r.formula_dev, r.maxstep, r.meanstep), ","))
        end
    end
    open(joinpath(@__DIR__, "results", "r7_summary.md"), "w") do io
        println(io, "# R7 summary (exhaustive over each field; $(SAMPLES) random maps per randomized row; $(round(elapsed; digits = 1)) s)\n")
        println(io, "## 1. Value range of w_d = syndrome_weight(⋅, d)\n")
        println(io, "supp: coordinates on which W = φ_d(F) is not identically zero; merged: classes of ≥ 2 coordinates that agree on W; step: max |w_d(x ⊻ e_i) − w_d(x)|.\n")
        println(io, "| field | encoding | n | d | n − d | values | gaps | supp | merged | step |")
        println(io, "|---|---|---|---|---|---|---|---|---|---|")
        foreach(l -> println(io, l), profiles)
        println(io, "\n## 2. Single-bit neighbour correlation of g = w_d ∘ T\n")
        println(io, "ρ: Pearson correlation of (g(x), g(x ⊻ e_i)) over all x, i; mean ± sd over the sampled maps, [min, max]. formula: max |ρ − exact formula| (F_2-affine rows). E[ρ] over random F_2-affine maps is −1/(2^n − 1) exactly.\n")
        println(io, "| field | n | d | map | ρ mean | ρ sd | ρ min | ρ max | formula dev | max step | mean step |")
        println(io, "|---|---|---|---|---|---|---|---|---|---|---|")
        for r in rows
            c = r.corr
            sd = length(c) > 1 ? std(c) : 0.0
            println(io, "| $(r.field) | $(r.n) | $(r.d) | $(r.map) | $(fmt(mean(c))) | $(fmt(sd)) | $(fmt(minimum(c))) | " *
                        "$(fmt(maximum(c))) | $(isnan(r.formula_dev) ? "–" : @sprintf("%.1e", r.formula_dev)) | $(r.maxstep) | $(fmt(r.meanstep)) |")
        end
        println(io, "\n## 3. Nimber high-bit length ℓ_j on GF256, before and after inversion\n")
        println(io, "| j | level 2^j | ρ(ℓ_j) | max step | ρ(ℓ_j ∘ inv) | max step |")
        println(io, "|---|---|---|---|---|---|")
        foreach(l -> println(io, l), ldist)
    end
    println("R7 done in $(round(elapsed; digits = 1)) s")
end

main()
