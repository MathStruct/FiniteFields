# The R8 measurements ("Subfield-guided learning", backlog R8): the transverse gate of J14 as a
# controlled-degree activation, and the norm readout N_{F/E}(Ax + b) of J12, both measured with the
# algebraic degree over F_2 of J15. Builds on GradedDistance.jl (include that first).
#   max_run              the longest run of ones in an unsigned integer (bit scan)
#   gate_steps           applications of transverse_gate until x lies in E
#   gate_power           x ↦ transverse_gate applied t times
#   contraction_table    counts of (transverse weight before, after one gate step) over all of F
#   random_bitaffine_rank  a random F_2-affine map x ↦ Lx + b with rank L = r exactly
#   layered              x ↦ act(A_t(… act(A_1 x)))  for affine layers A_i and an activation act
module ControlledDegree

using FiniteFieldArithmetic, Random
using FiniteFieldArithmetic: bits, unsafe_frombits
using ..GradedDistance: field_elements, storage_type, BitAffine, gf2_rank

export max_run, gate_steps, gate_power, contraction_table, random_bitaffine_rank, layered

"The length of the longest run of consecutive set bits of `c` (by scanning the bits)."
function max_run(c::Unsigned)
    best = run = 0
    while c != 0
        run = isodd(c) ? run + 1 : 0
        best = max(best, run)
        c >>= 1
    end
    return best
end

"The number of applications of `transverse_gate(S, ⋅)` that take `x` into E (0 for x ∈ E)."
function gate_steps(S::SubfieldSplitting, x)
    s = 0
    while transverse_weight(S, x) != 0
        x = transverse_gate(S, x)
        s += 1
    end
    return s
end

"`transverse_gate(S, ⋅)` applied `t` times."
function gate_power(S::SubfieldSplitting, x, t::Int)
    for _ in 1:t
        x = transverse_gate(S, x)
    end
    return x
end

"""
    contraction_table(S, F) -> Matrix{Int}

`M[w + 1, w′ + 1]`: the number of x ∈ F with transverse weight w and transverse weight w′ after
one gate step (rows and columns 0 … n - d).
"""
function contraction_table(S::SubfieldSplitting, ::Type{F}) where {F}
    m = degree(F) - S.d
    M = zeros(Int, m + 1, m + 1)
    for x in field_elements(F)
        M[transverse_weight(S, x) + 1, transverse_weight(S, transverse_gate(S, x)) + 1] += 1
    end
    return M
end

"""
    random_bitaffine_rank(rng, T, n, r) -> BitAffine{T}

A random F_2-affine map x ↦ Lx + b on n-bit storage `T` with rank L = r exactly: the columns are
random combinations of r random independent vectors, rejected until they span all r of them.
Not uniform among rank-r maps (no claim made); `b` is uniform.
"""
function random_bitaffine_rank(rng::AbstractRNG, ::Type{T}, n::Int, r::Int) where {T <: Unsigned}
    0 <= r <= n || throw(ArgumentError("rank $r outside 0:$n"))
    mask = n == 8 * sizeof(T) ? typemax(T) : (T(1) << n) - T(1)
    V = T[]
    while length(V) < r
        v = rand(rng, T) & mask
        gf2_rank(T[V; v]) == length(V) + 1 && push!(V, v)
    end
    while true
        cols = T[reduce(⊻, (V[j] for j in 1:r if rand(rng, Bool)); init = zero(T)) for _ in 1:n]
        gf2_rank(cols) == r && return BitAffine(cols, rand(rng, T) & mask)
    end
end

"x ↦ act(A_t(… act(A_1(x)))) for the layers `As` (applied first to last)."
layered(act, As) = x -> foldl((y, A) -> act(A(y)), As; init = x)

end # module
