# R4: the large-field experiment (Backlog R4; note vault/Research/Learning as decoding.md),
# on FiniteFieldArithmetic.jl's nimber fields GF256 = GF(2^8) and GF2_16 = GF(2^16).
# Targets f : GF(2^n)^k -> GF(2^n), affine (r = 1) or quadratic (r = 2) over GF(2^n) with uniform
# random coefficients. Data: m uniform inputs, labels f(x), a fraction eta replaced by a
# different random element. Learners: field (Gaussian elimination over GF(2^n) on the monomials;
# RANSAC if eta > 0), bits (the same over GF(2) on the F2-monomials of degree <= r of the n k
# input bits), rda (reverse derivative ascent on those features), mlp (ReLU 2 x 256 on the bits).
# Metric: exact accuracy on 1000 fresh inputs against the clean target.
# Run:  nix develop .#julia -c julia --project=research/finite_learning \
#           research/finite_learning/r4_experiment.jl [--quick]
using FiniteFieldArithmetic, Random, Printf
include(joinpath(@__DIR__, "FiniteLearning.jl"))
using .FiniteLearning

const QUICK = "--quick" in ARGS
const CFG = QUICK ?
    (fields = (GF256,), ks = (1, 2), etas = (0.0, 0.1), seeds = 2, ms = [4, 16, 64, 256],
     slow_ms = [64, 256], slow_seeds = 1, trials = 300, budget = 2.0, rda_epochs = 10,
     mlp_epochs = 100, mlp_budget = 5.0) :
    (fields = (GF256, GF2_16), ks = (1, 2, 4), etas = (0.0, 0.1), seeds = 3,
     ms = [2, 4, 8, 16, 32, 64, 128, 256, 512, 1024, 2048, 4096],
     slow_ms = [64, 256, 1024, 4096], slow_seeds = 2, trials = 2000, budget = 5.0,
     rda_epochs = 20, mlp_epochs = 300, mlp_budget = 10.0)
const OUT = joinpath(@__DIR__, "results")

function corrupt!(y::Vector{F}, eta, rng) where {F}
    for i in eachindex(y)
        rand(rng) < eta || continue
        e = rand(rng, F)
        while iszero(e); e = rand(rng, F); end
        y[i] += e
    end
    return y
end

function run_config!(rows, ::Type{F}, k, r, cls, eta, seed, rng) where {F}
    n = degree(F)
    mons = monomials(k, r); bmons = bit_monomials(n * k, r)
    N, N2 = length(mons), length(bmons)
    c = rand(rng, F, N)
    Xall = rand(rng, F, maximum(CFG.ms), k)
    yall = corrupt!(features(Xall, mons) * c, eta, rng)
    Xt = rand(rng, F, 1000, k); yt = features(Xt, mons) * c
    Phit = bit_features(to_bits(Xt), bmons)
    for m in CFG.ms
        X, y = Xall[1:m, :], yall[1:m]
        B, Yb = to_bits(X), to_bits(reshape(y, :, 1))
        rec(learner, acc, t) = push!(rows, (; n, k, cls, eta, seed, m, N, N2, learner, acc, time = t))
        # field
        t = time()
        V = features(X, mons)
        s = if eta == 0
            sol, _ = field_solve(V, y); sol === nothing ? fill(zero(F), N) : sol
        else
            m >= N ? first(field_ransac(V, y, rng; trials = CFG.trials, budget = CFG.budget)) :
                     fill(zero(F), N)
        end
        rec("field", accuracy(features(Xt, mons) * s, yt), time() - t)
        # bits
        Phi = bit_features(B, bmons)
        t = time()
        Θ = if eta == 0
            first(bit_solve(Phi, Yb))
        else
            m >= N2 ? first(bit_ransac(Phi, Yb, rng; trials = CFG.trials, budget = CFG.budget)) :
                      Matrix{Bool}(falses(N2, n))
        end
        rec("bits", accuracy(bit_predict(Phit, Θ, F), yt), time() - t)
        (m in CFG.slow_ms && seed < CFG.slow_seeds) || continue
        # rda
        t = time()
        Θ = rda_fit(Phi, Yb, rng; epochs = CFG.rda_epochs, budget = CFG.budget)
        rec("rda", accuracy(bit_predict(Phit, Θ, F), yt), time() - t)
        # mlp
        t = time()
        model = mlp_fit(B, Yb, rng; hidden = 256, epochs = CFG.mlp_epochs, budget = CFG.mlp_budget)
        rec("mlp", accuracy(vec(from_bits(model(to_bits(Xt)), F)), yt), time() - t)
    end
end

function write_csv(path, rows)
    open(path, "w") do io
        println(io, join(keys(rows[1]), ","))
        for r in rows
            println(io, join((x isa AbstractString ? x : string(x) for x in values(r)), ","))
        end
    end
end

"m* = least m with accuracy 1.0 on every seed; mean accuracy and time at the largest m."
function summarize(path, rows)
    keyof(r) = (r.n, r.k, r.cls, r.eta, r.learner)
    order = Dict("field" => 1, "bits" => 2, "rda" => 3, "mlp" => 4)
    keys_ = sort(unique(keyof.(rows)); by = x -> (x[1:4]..., order[x[5]]))
    open(path, "w") do io
        println(io, "| n | k | target | eta | N (field) | N2 (bits) | learner | m* (exact on all seeds) ",
                "| accuracy at largest m | mean time at largest m (s) |")
        println(io, "|---|---|---|---|---|---|---|---|---|---|")
        for key in keys_
            rs = filter(r -> keyof(r) == key, rows)
            ms = sort(unique(r.m for r in rs))
            mstar = findfirst(m -> all(r.acc == 1.0 for r in rs if r.m == m), ms)
            mx = ms[end]; at = filter(r -> r.m == mx, rs)
            acc = sum(r.acc for r in at) / length(at); tm = sum(r.time for r in at) / length(at)
            @printf(io, "| %d | %d | %s | %.1f | %d | %d | %s | %s | %.3f (m=%d) | %.3g |\n",
                    key[1], key[2], key[3], key[4], rs[1].N, rs[1].N2, key[5],
                    mstar === nothing ? "> $mx" : string(ms[mstar]), acc, mx, tm)
        end
    end
end

function main()
    mkpath(OUT)
    rng0 = Xoshiro(2026)
    rows = NamedTuple[]
    t0 = time()
    tag = QUICK ? "_quick" : ""
    for F in CFG.fields, k in CFG.ks, (r, cls) in ((1, "affine"), (2, "quadratic")),
        eta in CFG.etas, seed in 0:CFG.seeds-1
        run_config!(rows, F, k, r, cls, eta, seed, Xoshiro(rand(rng0, UInt64)))
        @printf("[%7.1fs] n=%d k=%d %s eta=%.1f seed=%d done\n", time() - t0, degree(F), k, cls,
                eta, seed)
        flush(stdout)
        write_csv(joinpath(OUT, "r4_raw$tag.csv"), rows)
    end
    summarize(joinpath(OUT, "r4_summary$tag.md"), rows)
    print(read(joinpath(OUT, "r4_summary$tag.md"), String))
end

main()
