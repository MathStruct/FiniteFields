# The R7 measurements ("Subfield-guided learning", backlog R7): the Frobenius syndrome
# φ_d(x) = x^(2^d) + x as a graded additive distance to the subfield GF(2^d), and what an
# F_2-affine map or field inversion before it does to that distance.
#   field_elements      all 2^n elements of F, indexed by their stored bits (bits + 1)
#   subfield_members    the x with element_degree(x) | d, i.e. GF(2^d) ⊂ F
#   weight_profile      the values taken by w_d = syndrome_weight(⋅, d) and its largest change
#                       under a single-bit flip of x
#   image_classes       the coordinates of the image W = φ_d(F) grouped by equal coordinate
#                       functionals on W (the data of the exact correlation formula)
#   neighbour_correlation   Pearson correlation of (g(x), g(x ⊻ e_i)) over all x and all i
#   affine_correlation  the exact value of that correlation for g = w_d ∘ T, T an F_2-affine
#                       bijection (derivation in vault/Research/Subfield-guided learning.md, "Results of R7")
#   BitAffine           an F_2-affine map x ↦ Lx + b on the stored bits
module GradedDistance

using FiniteFieldArithmetic, Random
using FiniteFieldArithmetic: bits, unsafe_frombits

export field_elements, unit_vector, element_degree, subfield_members, weight_profile, image_classes,
       neighbour_correlation, flip_steps, affine_correlation, BitAffine, random_bitaffine,
       storage_type

storage_type(::Type{F}) where {F} = typeof(bits(zero(F)))

"All elements of `F` (n ≤ 16), element `k + 1` having stored bits `k`."
function field_elements(::Type{F}) where {F}
    n = degree(F)
    n <= 16 || throw(ArgumentError("exhaustive only for n ≤ 16"))
    T = storage_type(F)
    return F[unsafe_frombits(F, T(k)) for k in 0:(2^n - 1)]
end

"The element whose stored bits are the unit vector `e_i` (`i = 0, …, n - 1`)."
unit_vector(::Type{F}, i::Int) where {F} = unsafe_frombits(F, storage_type(F)(1) << i)

"""
    element_degree(x) -> Int

The least e ≥ 1 with x^(2^e) = x, by repeated squaring with the field's own `*` (not through the
Frobenius tables of `frobenius_syndrome`): the degree of the smallest subfield containing x.
"""
function element_degree(x)
    y, e = x * x, 1
    while y != x
        y, e = y * y, e + 1
    end
    return e
end

"The elements of `F` lying in GF(2^d): those whose `element_degree` divides d."
subfield_members(::Type{F}, d::Int) where {F} =
    [x for x in field_elements(F) if d % element_degree(x) == 0]

"""
    weight_profile(F, d) -> (values, maxstep)

`values`: the sorted set of `syndrome_weight(x, d)` over all x ∈ F. `maxstep`: the largest
`|w_d(x ⊻ e_i) - w_d(x)|` over all x and all bit positions i.
"""
function weight_profile(::Type{F}, d::Int) where {F}
    xs = field_elements(F)
    w = [syndrome_weight(x, d) for x in xs]
    return sort!(unique(w)), maximum(flip_steps(w, degree(F)))
end

"For a function given by its values `g[k + 1]` on the stored bits `k`: all `|g(x ⊻ e_i) - g(x)|`."
function flip_steps(g::AbstractVector{<:Real}, n::Int)
    return [abs(g[(k ⊻ (1 << i)) + 1] - g[k + 1]) for k in 0:(2^n - 1) for i in 0:(n - 1)]
end

"""
    neighbour_correlation(g, n) -> Float64

Pearson correlation of the pairs `(g(x), g(x ⊻ e_i))` over all `x ∈ F_2^n` and all `i`, `g` given
by its values on the stored bits (`g[k + 1]`). `NaN` if `g` is constant.
"""
function neighbour_correlation(g::AbstractVector{<:Real}, n::Int)
    s1 = s2 = s11 = s22 = s12 = 0.0
    N = 0
    for k in 0:(2^n - 1), i in 0:(n - 1)
        a = Float64(g[k + 1])
        b = Float64(g[(k ⊻ (1 << i)) + 1])
        s1 += a; s2 += b; s11 += a * a; s22 += b * b; s12 += a * b
        N += 1
    end
    cov = s12 / N - (s1 / N) * (s2 / N)
    v1 = s11 / N - (s1 / N)^2
    v2 = s22 / N - (s2 / N)^2
    return (v1 <= 1e-12 || v2 <= 1e-12) ? NaN : cov / sqrt(v1 * v2)
end

"""
    image_classes(F, d) -> Vector{Vector{Int}}

The coordinates (0-based bit positions) on which the image W = φ_d(F) is not identically zero,
grouped so that two coordinates share a class exactly when they agree on every vector of W.
Computed from the images φ_d(e_i) of the unit vectors, which span W.
"""
function image_classes(::Type{F}, d::Int) where {F}
    n = degree(F)
    gens = [bits(frobenius_syndrome(unit_vector(F, i), d)) for i in 0:(n - 1)]
    # the functional of coordinate j on W is determined by its values on the spanning set
    sig = Dict{Vector{Bool}, Vector{Int}}()
    for j in 0:(n - 1)
        s = [isodd(g >> j) for g in gens]
        any(s) || continue
        push!(get!(sig, s, Int[]), j)
    end
    return sort!(collect(values(sig)); by = first)
end

"""
    BitAffine(cols, b)

The F_2-affine map x ↦ Lx + b on stored bits: `cols[i + 1] = L e_i`.
"""
struct BitAffine{T <: Unsigned}
    cols::Vector{T}
    b::T
end

function (A::BitAffine{T})(k::T) where {T}
    acc = A.b
    i = 1
    while k != 0
        isodd(k) && (acc ⊻= A.cols[i])
        k >>= 1
        i += 1
    end
    return acc
end

(A::BitAffine)(x::F) where {F <: BinaryFieldElement} = unsafe_frombits(F, A(bits(x)))

"A uniformly random invertible F_2-affine map on n-bit storage `T` (rejection sampling on L)."
function random_bitaffine(rng::AbstractRNG, ::Type{T}, n::Int) where {T <: Unsigned}
    mask = n == 8 * sizeof(T) ? typemax(T) : (T(1) << n) - T(1)
    while true
        cols = T[rand(rng, T) & mask for _ in 1:n]
        gf2_rank(cols) == n && return BitAffine(cols, rand(rng, T) & mask)
    end
end

function gf2_rank(cols::Vector{T}) where {T}
    basis = T[]                     # reduced vectors with distinct leading bits
    for c in cols
        for v in basis
            c = min(c, c ⊻ v)
        end
        if c != 0
            push!(basis, c)
            sort!(basis; rev = true)
        end
    end
    return length(basis)
end

"""
    affine_correlation(F, d, A::BitAffine) -> Float64

The exact neighbour correlation of g = w_d ∘ A over F: with v_i = φ_d(L e_i) and the classes C of
`image_classes(F, d)` (sizes c_C),

    ρ = (1/n) Σ_i Σ_C c_C² (-1)^{v_i[C]} / Σ_C c_C²,

where v_i[C] is the common bit of v_i on the class C. `NaN` when d = n (w_d ≡ 0).
"""
function affine_correlation(::Type{F}, d::Int, A::BitAffine) where {F}
    n = degree(F)
    cls = image_classes(F, d)
    isempty(cls) && return NaN
    den = sum(length(c)^2 for c in cls)
    tot = 0.0
    for i in 0:(n - 1)
        Le = unsafe_frombits(F, A.cols[i + 1])
        v = bits(frobenius_syndrome(Le, d))
        tot += sum(length(c)^2 * (isodd(v >> first(c)) ? -1 : 1) for c in cls) / den
    end
    return tot / n
end

end
