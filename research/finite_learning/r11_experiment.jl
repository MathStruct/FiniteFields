# R11: the (1 + λ) evolution-strategy baseline (backlog R11), the control for R10: can a local
# search without an algebraic solver learn one layer f(x) = act(Ax + b), and does the graded
# distance of R7 (syndrome weight of the pre-activations) help it? Writes results/r11_rates.csv and
# results/r11_summary.md.
# Run: nix develop .#julia -c julia --project=research/finite_learning research/finite_learning/r11_experiment.jl
using FiniteFieldArithmetic, Random, Printf, Statistics
using FiniteFieldArithmetic: bits
include(joinpath(@__DIR__, "GradedDistance.jl"))
using .GradedDistance
include(joinpath(@__DIR__, "ControlledDegree.jl"))
using .ControlledDegree
include(joinpath(@__DIR__, "FiniteLearning.jl"))
include(joinpath(@__DIR__, "SubfieldLattice.jl"))
using .SubfieldLattice: random_over
include(joinpath(@__DIR__, "EvolutionSearch.jl"))
using .EvolutionSearch

const SAMPLES = 24          # training samples per run
const LAMBDA = 16           # offspring per generation
# field, subfield degree d for the gate and the regulariser, trials, evaluation budget
const CONFIGS = ((nim_field(4), 2, 16, 200_000),
                 (nim_field(6), 2, 16, 200_000),
                 (nim_field(6), 3, 16, 200_000),
                 (GF256, 4, 12, 200_000),
                 (nim_field(12), 6, 8, 100_000))
const LEARNERS = (("ES, mismatch loss", :es, :mismatch, 0.0),
                  ("ES, Hamming loss", :es, :hamming, 0.0),
                  ("ES, Hamming + 0.1 · syndrome", :es, :hamming, 0.1),
                  ("ES, Hamming + 1.0 · syndrome", :es, :hamming, 1.0),
                  ("ES, degree fitness (data-free)", :es, :degree, 0.0),
                  ("random search, Hamming loss", :rs, :hamming, 0.0))

med(v) = isempty(v) ? NaN : median(v)
fmt(x) = isnan(x) ? "-" : string(round(Int, x))

"One row of the table: `trials` runs of one learner on one activation and one kind of target."
function run_row(rng, F, d, trials, budget, act, target_kind, learner)
    n = degree(F)
    T = storage_type(F)
    name, kind, loss, alpha = learner
    xs_all = field_elements(F)
    solved_evals, finals, gens, generalises = Int[], Float64[], Int[], Bool[]
    for _ in 1:trials
        A = target_kind === :generic ? random_bitaffine(rng, T, n) : random_structured_layer(rng, F, d)
        xs = random_over(rng, F, n, SAMPLES)
        ys = layer_map(act, A).(xs)
        fit = make_fitness(loss, act, xs, ys; d, alpha)
        solved(B) = mismatch_loss(act, B, xs, ys) == 0
        r = kind === :es ?
            es_search(rng, fit, random_bitaffine(rng, T, n); solved, lambda = LAMBDA, max_evals = budget) :
            random_search(rng, fit, T, n; solved, max_evals = budget)
        push!(finals, mismatch_loss(act, r.best, xs, ys) / SAMPLES)
        if r.solved
            push!(solved_evals, r.evals)
            kind === :es && push!(gens, r.gens)              # generations of the successful runs
            ys_all = layer_map(act, A).(xs_all)             # exhaustive check of the found layer
            push!(generalises, mismatch_loss(act, r.best, xs_all, ys_all) == 0)
        end
    end
    return (; field = string(F), n, d, act = act === inv_act ? "inversion" : "gate",
            target = String(target_kind), learner = name, trials,
            solved = length(solved_evals), median_evals = med(solved_evals),
            mean_final_err = mean(finals), median_gens = med(gens),   # solved runs only
            generalised = count(generalises))
end

"""
    landscape_row(rng, F, act; samples, kmax)

The landscape: mean Hamming loss (over all of F as the sample set) of a parent perturbed by `k`
flip attempts with replacement, against the loss of an independent random layer. Explains the difference between
the activations without any search.
"""
function landscape_row(rng, F, act; samples = 40, kmax = 6)
    n = degree(F)
    T = storage_type(F)
    xs = field_elements(F)
    A = random_bitaffine(rng, T, n)
    ys = layer_map(act, A).(xs)
    hl(B) = hamming_loss(act, B, xs, ys)
    means = Float64[]
    for k in 1:kmax
        v = Float64[]
        for _ in 1:samples
            B = A
            for _ in 1:k                                     # exactly k single-bit flips
                i, bit = rand(rng, 0:n), rand(rng, 0:(n - 1))
                B = if i == 0
                    BitAffine(copy(B.cols), B.b ⊻ (one(T) << bit))
                else
                    c = copy(B.cols); c[i] ⊻= one(T) << bit; BitAffine(c, B.b)
                end
            end
            push!(v, hl(B))
        end
        push!(means, mean(v))
    end
    rand_loss = mean(hl(random_bitaffine(rng, T, n)) for _ in 1:samples)
    return (; field = string(F), act = act === inv_act ? "inversion" : "gate",
            n, total = n * length(xs), means, rand_loss)
end

function main()
    rng = Xoshiro(11)
    t0 = time()
    rows = NamedTuple[]
    for (F, d, trials, budget) in CONFIGS
        acts = ((inv_act), (gate_act(SubfieldSplitting(F, d))))
        for act in acts, target in (:generic, :structured), learner in LEARNERS
            push!(rows, run_row(rng, F, d, trials, budget, act, target, learner))
        end
    end
    land = NamedTuple[]
    for F in unique(c[1] for c in CONFIGS),
        act in (inv_act, gate_act(SubfieldSplitting(F, degree(F) ÷ 2)))
        push!(land, landscape_row(rng, F, act))
    end
    secs = time() - t0
    dir = joinpath(@__DIR__, "results")

    open(joinpath(dir, "r11_rates.csv"), "w") do io
        println(io, "field,n,d,activation,target,learner,trials,solved,median_evals,median_gens,mean_final_error,generalised")
        for r in rows
            @printf(io, "\"%s\",%d,%d,%s,%s,\"%s\",%d,%d,%s,%s,%.3f,%d\n", r.field, r.n, r.d, r.act,
                    r.target, r.learner, r.trials, r.solved, fmt(r.median_evals), fmt(r.median_gens),
                    r.mean_final_err, r.generalised)
        end
    end

    open(joinpath(dir, "r11_summary.md"), "w") do io
        @printf(io, "# R11 summary (%d samples per run, λ = %d, per-bit mutation rate 1/(n(n+1)), neutral acceptance; %.0f s)\n\n",
                SAMPLES, LAMBDA, secs)
        println(io, "Success = zero mismatches on the training samples within the evaluation budget; ",
                "*generalised* = of the successes, how many also match the target on all of F; ",
                "*final error* = mean fraction of mismatched training samples of the best layer found (over all trials); "*
                "*median evals* and *median gens* are over the successful runs. ",
                "The regularised fitness is Hamming loss + α · Σ_i w_H(φ_d(Ax_i + b)) (R7).\n")
        println(io, "| field | n | d | activation | target | learner | trials | solved | median evals | median gens | final error | generalised |")
        println(io, "|---|---|---|---|---|---|---|---|---|---|---|---|")
        for r in rows
            @printf(io, "| %s | %d | %d | %s | %s | %s | %d | %d | %s | %s | %.2f | %d |\n",
                    r.field, r.n, r.d, r.act, r.target, r.learner, r.trials, r.solved,
                    fmt(r.median_evals), fmt(r.median_gens), r.mean_final_err, r.generalised)
        end
        println(io, "\n## The landscape: mean Hamming loss after k flip attempts (repeats can cancel) (all of F as the sample set, gate at d = n/2)\n")
        println(io, "`random` is the loss of an independent uniform layer, `total` = n · 2^n the loss of ",
                "an unrelated bit string; a searchable landscape needs the loss at small k well below `random`.\n")
        println(io, "| field | activation | total | k = 1 | 2 | 3 | 4 | 5 | 6 | random |")
        println(io, "|---|---|---|---|---|---|---|---|---|---|")
        for r in land
            @printf(io, "| %s | %s | %d | %s | %.0f |\n", r.field, r.act, r.total,
                    join((@sprintf("%.0f", m) for m in r.means), " | "), r.rand_loss)
        end
    end
    @printf("R11 done in %.0f s\n", secs)
end

main()
