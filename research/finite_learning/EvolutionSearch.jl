# The R11 baseline ("Subfield-guided learning", backlog R11): a (1 + λ) evolution strategy over the
# parameters of one layer f(x) = act(Ax + b), with no algebraic solver. The activation is either
# inversion (the model of the note, σ(0) = 0) or the transverse gate of R8 (controlled degree). The
# questions: does the graded distance of R7 (the Frobenius syndrome weight of the pre-activations)
# help such a search as a regularisation term, and does the `minimal_degree` fitness of the
# needle-in-plateau obstruction fail as expected?
#   inv_act              σ(x) = x^(-1), σ(0) = 0; gate_act(S) the R8 transverse gate as activation
#   layer_map            x ↦ act(Ax + b) for a BitAffine A (GradedDistance)
#   mismatch_loss        #{i : act(Ax_i + b) ≠ y_i}, the step loss
#   hamming_loss         Σ_i w_H(act(Ax_i + b) ⊻ y_i), the graded loss on the bit encoding
#   degree_loss          Σ_i minimal_degree(act(Ax_i + b)), data-free: the obstruction's fitness
#   syndrome_penalty     Σ_i w_H(φ_d(Ax_i + b)), the R7 regulariser on the pre-activations
#   make_fitness         a loss closure: :mismatch, :hamming or :degree, plus α · syndrome_penalty
#   mutate               per-bit flips of (A, b) at a given rate, the ES mutation operator
#   es_search            (1 + λ) ES: λ offspring per generation, the best replaces the parent
#                        (`accept = :neutral` also on equal fitness); counts fitness evaluations
#   random_search        the same budget spent on independent uniform parameters (the control)
#   random_structured_layer   x ↦ a x + b with a ∈ GF(2^d)^×, b ∈ GF(2^d), as a BitAffine: a layer
#                             that respects the subfield (R7: the slope survives such layers)
module EvolutionSearch

using FiniteFieldArithmetic, Random
using FiniteFieldArithmetic: bits, unsafe_frombits
using ..GradedDistance: BitAffine, random_bitaffine, field_elements, storage_type, unit_vector,
                        subfield_members

export inv_act, gate_act, layer_map, mismatch_loss, hamming_loss, degree_loss, syndrome_penalty,
       make_fitness, mutate, es_search, random_search, random_structured_layer, default_rate

"σ(0) = 0, σ(x) = x^(-1) otherwise: the note's activation (inversion after `reduce`)."
inv_act(x) = iszero(x) ? x : inv(x)

"The transverse gate of J14/R8 as an activation: x_E + g(x_⊥), g(c) = c & (c >> 1)."
gate_act(S::SubfieldSplitting) = x -> transverse_gate(S, x)

"The one-layer network x ↦ act(Ax + b)."
layer_map(act, A::BitAffine) = x -> act(A(x))

# ------------------------------------------------------------------------- losses (minimised)

"#{i : act(Ax_i + b) ≠ y_i}."
function mismatch_loss(act, A::BitAffine, xs::AbstractVector{F}, ys::AbstractVector{F}) where {F}
    c = 0
    for i in eachindex(xs, ys)
        act(A(xs[i])) == ys[i] || (c += 1)
    end
    return c
end

"Σ_i w_H(act(Ax_i + b) ⊻ y_i) on the stored bits: the mismatch loss graded by wrong bits."
function hamming_loss(act, A::BitAffine, xs::AbstractVector{F}, ys::AbstractVector{F}) where {F}
    c = 0
    for i in eachindex(xs, ys)
        c += count_ones(bits(act(A(xs[i]))) ⊻ bits(ys[i]))
    end
    return c
end

"""
    degree_loss(act, A, xs)

Σ_i minimal_degree(act(Ax_i + b)): the fitness "the outputs reduce into a small subfield" of the
needle-in-plateau obstruction. It does not see the labels; its global minimum (one per sample) is
attained by constant networks whose output lies in GF(2).
"""
function degree_loss(act, A::BitAffine, xs::AbstractVector{F}) where {F}
    c = 0
    for x in xs
        c += minimal_degree(act(A(x)))
    end
    return c
end

"Σ_i w_H(φ_d(Ax_i + b)), φ_d the Frobenius syndrome (J13): the R7 regulariser."
function syndrome_penalty(A::BitAffine, xs::AbstractVector{F}, d::Int) where {F}
    c = 0
    for x in xs
        c += syndrome_weight(A(x), d)
    end
    return c
end

"""
    make_fitness(kind, act, xs, ys; d = 0, alpha = 0.0) -> (A -> Float64)

The fitness minimised by `es_search`: `kind` is `:mismatch`, `:hamming` (both data losses) or
`:degree` (the data-free fitness of the obstruction), plus `alpha * syndrome_penalty(A, xs, d)`
when `alpha > 0` (then `d` is required).
"""
function make_fitness(kind::Symbol, act, xs::AbstractVector{F}, ys::AbstractVector{F};
                      d::Int = 0, alpha::Float64 = 0.0) where {F}
    base = if kind === :mismatch
        A -> Float64(mismatch_loss(act, A, xs, ys))
    elseif kind === :hamming
        A -> Float64(hamming_loss(act, A, xs, ys))
    elseif kind === :degree
        A -> Float64(degree_loss(act, A, xs))
    else
        throw(ArgumentError("kind must be :mismatch, :hamming or :degree, got :$kind"))
    end
    alpha == 0.0 && return base
    (1 <= d <= degree(F) && degree(F) % d == 0) ||
        throw(ArgumentError("alpha > 0 needs a subfield degree d | n"))
    return A -> base(A) + alpha * syndrome_penalty(A, xs, d)
end

# ------------------------------------------------------------------------- the (1 + λ) ES

"The standard per-bit mutation rate for the n(n + 1) parameter bits: one expected flip."
default_rate(n::Int) = 1 / (n * (n + 1))

"""
    mutate(rng, A, rate) -> BitAffine

An offspring of `A`: every one of the n(n + 1) parameter bits (the n columns and the shift) is
flipped independently with probability `rate`, inside the n-bit mask. `A` is not modified.
"""
function mutate(rng::AbstractRNG, A::BitAffine{T}, rate::Float64) where {T}
    n = length(A.cols)
    mask = n == 8 * sizeof(T) ? typemax(T) : (T(1) << n) - T(1)
    flip() = begin
        v = zero(T)
        for i in 0:(n - 1)
            rand(rng) < rate && (v |= one(T) << i)
        end
        v & mask
    end
    return BitAffine(T[c ⊻ flip() for c in A.cols], (A.b ⊻ flip()) & mask)
end

"""
    es_search(rng, fit, init; solved, lambda = 16, max_evals = 100_000, rate = default_rate(n),
              accept = :neutral)
        -> (; best, fitness, evals, gens, solved, trace, init)

A (1 + λ) evolution strategy minimising `fit` over the layer parameters, starting at `init`: each
generation draws λ offspring by `mutate` and takes the best one, which replaces the parent if its
fitness is below (`accept = :strict`) or at most (`accept = :neutral`, the default: neutral drift
along the plateaus) the parent's. Stops when `solved(best)` holds or the budget `max_evals` of
fitness evaluations is spent (checked per generation, so at most λ − 1 extra evaluations).
`solved` is the success test, kept apart from the fitness: a search on the degree fitness is still
judged by the data. `trace` holds the parent's fitness per generation (`trace[1]` = `init`'s),
`evals` counts the calls to `fit` after the first.
"""
function es_search(rng::AbstractRNG, fit, init::BitAffine{T}; solved,
                   lambda::Int = 16, max_evals::Int = 100_000,
                   rate::Float64 = default_rate(length(init.cols)),
                   accept::Symbol = :neutral) where {T}
    lambda >= 1 || throw(ArgumentError("lambda must be positive"))
    accept in (:strict, :neutral) || throw(ArgumentError("accept must be :strict or :neutral"))
    better = accept === :neutral ? (<=) : (<)
    parent, pfit = init, fit(init)
    trace = Float64[pfit]
    evals, gens = 0, 0
    ok = solved(parent)
    while !ok && evals < max_evals
        gens += 1
        best, bfit = parent, pfit
        for _ in 1:lambda
            child = mutate(rng, parent, rate)
            cfit = fit(child)
            evals += 1
            better(cfit, bfit) && ((best, bfit) = (child, cfit))
        end
        if better(bfit, pfit) && !(best === parent)
            parent, pfit = best, bfit
            ok = solved(parent)
        end
        push!(trace, pfit)
    end
    return (; best = parent, fitness = pfit, evals, gens, solved = ok, trace, init)
end

"""
    random_search(rng, fit, F, n; solved, max_evals) -> (; best, fitness, evals, solved)

The control for `es_search`: the same budget spent on independent uniform invertible layers
(`random_bitaffine`), keeping the best fitness seen.
"""
function random_search(rng::AbstractRNG, fit, ::Type{T}, n::Int; solved,
                       max_evals::Int = 100_000) where {T <: Unsigned}
    best = random_bitaffine(rng, T, n)
    bfit = fit(best)
    evals = 0
    ok = solved(best)
    while !ok && evals < max_evals
        cand = random_bitaffine(rng, T, n)
        cfit = fit(cand)
        evals += 1
        if cfit <= bfit
            best, bfit = cand, cfit
            ok = solved(best)
        end
    end
    return (; best, fitness = bfit, evals, solved = ok)
end

# ------------------------------------------------------------------------- layers

"""
    random_structured_layer(rng, F, d) -> BitAffine

The F_2-affine map x ↦ a x + b with a uniform in GF(2^d)^× and b uniform in GF(2^d) ⊂ F, written on
the stored bits (column i = the bits of a·e_i). Since φ_d(a x + b) = a φ_d(x) for a, b ∈ GF(2^d),
its pre-activations have syndrome weight 0 exactly on GF(2^d): a layer of the kind whose slope R7
found to survive.
"""
function random_structured_layer(rng::AbstractRNG, ::Type{F}, d::Int) where {F}
    n = degree(F)
    n % d == 0 || throw(ArgumentError("GF(2^$d) is not a subfield of GF(2^$n)"))
    T = storage_type(F)
    E = subfield_members(F, d)
    a = rand(rng, [e for e in E if !iszero(e)])
    b = rand(rng, E)
    return BitAffine(T[bits(a * unit_vector(F, i)) for i in 0:(n - 1)], bits(b))
end

end # module
