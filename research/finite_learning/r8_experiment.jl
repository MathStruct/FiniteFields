# R8: controlled-degree activations and the norm readout, measured (backlog R8). Exhaustive over
# each field. Writes results/r8_degrees.csv and results/r8_summary.md.
# Run: nix develop .#julia -c julia --project=research/finite_learning research/finite_learning/r8_experiment.jl
using FiniteFieldArithmetic, Random, Printf, Statistics
using FiniteFieldArithmetic: bits, unsafe_frombits
include(joinpath(@__DIR__, "GradedDistance.jl"))
using .GradedDistance
include(joinpath(@__DIR__, "ControlledDegree.jl"))
using .ControlledDegree

const SAMPLES = 20
const GATE_CONFIGS = ((nim_field(6), 2), (nim_field(6), 3), (GF256, 1), (GF256, 2), (GF256, 4),
                      (nim_field(12), 4), (nim_field(12), 6),
                      (conway_field(6), 2), (conway_field(6), 3), (conway_field(8), 4))
rep(F) = F <: PolyElement ? "conway" : "rank"
subfield_type(F, d) = F <: PolyElement ? conway_field(d) : nim_field(d)
safeinv(x) = iszero(x) ? x : inv(x)
hist(v) = join(("$k:$(count(==(k), v))" for k in sort(unique(v))), " ")

# --- 1. the gate ----------------------------------------------------------------------------------
function gate_row(F, d)
    n = degree(F)
    S = SubfieldSplitting(F, d)
    xs = field_elements(F)
    off = [x for x in xs if transverse_weight(S, x) > 0]
    w(x) = transverse_weight(S, x)
    img = length(unique(transverse_gate(S, x) for x in xs))
    steps = [gate_steps(S, x) for x in off]
    sy = [(syndrome_weight(x, d), syndrome_weight(transverse_gate(S, x), d)) for x in off]
    inv_d = [w(safeinv(x)) - w(x) for x in off]
    return (; F = string(F), rep = rep(F), n, d, kind = S.kind, m = n - d, img,
            w0 = mean(w, off), w1 = mean(x -> w(transverse_gate(S, x)), off),
            maxsteps = maximum(steps), meansteps = mean(steps),
            syn_noninc = count(p -> p[2] <= p[1], sy) / length(sy),
            syn_dec = count(p -> p[2] < p[1], sy) / length(sy),
            syn_delta = mean(p -> p[2] - p[1], sy),
            inv_dec = count(<(0), inv_d) / length(inv_d), inv_delta = mean(inv_d),
            table = contraction_table(S, F),
            degs = [algebraic_degree(x -> gate_power(S, x, t), F) for t in 1:(n - d)])
end

# --- 2. the norm readout --------------------------------------------------------------------------
function norm_rows(rng, F)
    n = degree(F); k = n ÷ 4
    E = subfield_type(F, 4); T = storage_type(F)
    N(x) = field_norm(E, x)
    xs = field_elements(F)
    rows = NamedTuple[]
    push!(rows, (; F = string(F), map = "identity", rank = n, k, degs = [algebraic_degree(N, F)]))
    push!(rows, (; F = string(F), map = "ax + b, a ∈ F^×", rank = n, k,
                 degs = [algebraic_degree(x -> N(a * x + b), F)
                         for (a, b) in ((rand(rng, xs[2:end]), rand(rng, xs)) for _ in 1:SAMPLES)]))
    for r in n:-1:0
        degs = [algebraic_degree(x -> N(A(x)), F)
                for A in (r == n ? random_bitaffine(rng, T, n) : random_bitaffine_rank(rng, T, n, r)
                          for _ in 1:SAMPLES)]
        push!(rows, (; F = string(F), map = r == n ? "random F_2-affine, full rank" : "random F_2-affine",
                     rank = r, k, degs))
    end
    return rows
end

# --- 3. layered networks on GF256 -----------------------------------------------------------------
function layer_rows(rng)
    S = SubfieldSplitting(GF256, 4)
    acts = (("transverse gate", x -> transverse_gate(S, x)), ("inversion", safeinv))
    rows = NamedTuple[]
    for (name, act) in acts, t in 1:4
        nets = [layered(act, [random_bitaffine(rng, UInt8, 8) for _ in 1:t]) for _ in 1:SAMPLES]
        push!(rows, (; act = name, depth = t, readout = "none",
                     degs = [algebraic_degree(f, GF256) for f in nets]))
        push!(rows, (; act = name, depth = t, readout = "N_{F/E}(A·), E = GF16",
                     degs = [algebraic_degree(x -> field_norm(GF16, A(f(x))), GF256)
                             for (f, A) in ((f, random_bitaffine(rng, UInt8, 8)) for f in nets)]))
    end
    return rows
end

function main()
    rng = Xoshiro(8)
    t0 = time()
    gates = [gate_row(F, d) for (F, d) in GATE_CONFIGS]
    norms = vcat(norm_rows(rng, GF256), norm_rows(rng, nim_field(12)),
                 norm_rows(rng, conway_field(8)), norm_rows(rng, conway_field(12)))
    layers = layer_rows(rng)
    secs = time() - t0
    dir = joinpath(@__DIR__, "results")

    open(joinpath(dir, "r8_degrees.csv"), "w") do io
        println(io, "table,field,map,rank,k_or_depth,samples,degree_histogram")
        for r in norms
            println(io, "readout,\"$(r.F)\",\"$(r.map)\",$(r.rank),$(r.k),$(length(r.degs)),\"$(hist(r.degs))\"")
        end
        for r in layers
            println(io, "layers,GF256,\"$(r.act); readout $(r.readout)\",8,$(r.depth),$(length(r.degs)),\"$(hist(r.degs))\"")
        end
    end

    open(joinpath(dir, "r8_summary.md"), "w") do io
        @printf(io, "# R8 summary (exhaustive over each field; %d random maps per randomized row; %.1f s)\n\n", SAMPLES, secs)
        println(io, "## 1. The transverse gate σ_trans (J14, default g(c) = c & (c >> 1))\n")
        println(io, "m = n − d transverse coordinates; image: |σ_trans(F)|; w, w′: mean transverse weight off E before/after one step; ",
                "steps: applications until E (max, mean off E); syn ≤ / syn <: fraction of x ∉ E whose syndrome weight w_d (R7) ",
                "does not increase / strictly decreases under one step, Δsyn its mean change; inv <: fraction of x ∉ E whose ",
                "transverse weight strictly decreases under inversion, Δinv the mean change.\n")
        println(io, "| field | encoding | n | d | complement | m | image | w | w′ | steps max | steps mean | syn ≤ | syn < | Δsyn | inv < | Δinv |")
        println(io, "|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|")
        for g in gates
            @printf(io, "| %s | %s | %d | %d | %s | %d | %d | %.2f | %.2f | %d | %.2f | %.2f | %.2f | %+.2f | %.2f | %+.2f |\n",
                    g.F, g.rep, g.n, g.d, g.kind, g.m, g.img, g.w0, g.w1, g.maxsteps, g.meansteps,
                    g.syn_noninc, g.syn_dec, g.syn_delta, g.inv_dec, g.inv_delta)
        end
        println(io, "\n## 2. Contraction tables (rows: transverse weight w; entries: mean w′ after one step, and the count)\n")
        for g in gates
            M = g.table
            cells = ["w=$(w): " * @sprintf("%.2f", sum((0:g.m) .* M[w + 1, :]) / sum(M[w + 1, :])) * " ($(sum(M[w + 1, :])))"
                     for w in 0:g.m]
            println(io, "- $(g.F), d = $(g.d): ", join(cells, "; "))
        end
        println(io, "\n## 3. Algebraic degree of σ_trans^t, t = 1 … n − d\n")
        println(io, "| field | n | d | degrees |")
        println(io, "|---|---|---|---|")
        for g in gates
            println(io, "| $(g.F) | $(g.n) | $(g.d) | $(join(g.degs, ", ")) |")
        end
        println(io, "\n## 4. Readout f(x) = N_{F/E}(Ax + b), E = GF(2^4): histogram degree:count\n")
        println(io, "| field | k = n/4 | map | rank L | degrees |")
        println(io, "|---|---|---|---|---|")
        for r in norms
            println(io, "| $(r.F) | $(r.k) | $(r.map) | $(r.rank) | $(hist(r.degs)) |")
        end
        println(io, "\n## 5. Layered networks on GF256: act(A_t(… act(A_1 x))), random full-rank F_2-affine A_i\n")
        println(io, "| activation | depth | readout | degrees |")
        println(io, "|---|---|---|---|")
        for r in layers
            println(io, "| $(r.act) | $(r.depth) | $(r.readout) | $(hist(r.degs)) |")
        end
    end
    @printf("R8 done in %.1f s\n", secs)
end

main()
