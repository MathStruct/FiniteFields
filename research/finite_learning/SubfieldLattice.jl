# The R5 learners ("Learning as decoding", "The subfield lattice as an Occam ordering"):
# hypothesis classes graded by the subfields GF(2^d) ⊂ GF(2^n) of Conway's On_2.
#   subfield_basis      an F_2-basis of GF(2^d) inside GF(2^n): the rank basis of GF(2^d) carried
#                       over by the inclusion of On_2 (FiniteFieldArithmetic.DynNim, ADR-0007)
#   subfield_solve      Gaussian elimination for coefficients restricted to GF(2^d): each equation
#                       over GF(2^n) becomes n equations over GF(2) in d N unknown bits
#   srm                 structural risk minimization: the classes H_d from small to large
#                       (|H_d| = 2^(dN)), the first consistent one (with `unique`, the first whose
#                       solution is also unique)
#   linearized_*        the same for F_{2^d}-linear maps L(x) = Σ_l a_l x^(2^(d l)) (n/d unknowns
#                       over GF(2^n)); classes ordered by size 2^(n · n/d), i.e. large d first
module SubfieldLattice

using FiniteFieldArithmetic, Random
using FiniteFieldArithmetic: bits, to_static
using ..FiniteLearning: bit_solve, field_solve

export divisors_of, subfield_basis, random_over, subfield_solve, fixed_solve, srm,
       linearized_eval, linearized_solve, linearized_srm

divisors_of(n::Int) = [d for d in 1:n if n % d == 0]

"""
    subfield_basis(F, d)

The images in `F` = GF(2^n) of the rank basis 1 = b_0 < b_1 < … < b_{d-1} of GF(2^d) ⊂ On_2
(ADR-0005), by the canonical inclusion; computed with `DynNim` so that the same code serves every
pair d | n.
"""
function subfield_basis(::Type{F}, d::Int) where {F}
    n = degree(F)
    n % d == 0 || throw(ArgumentError("GF(2^$d) is not a subfield of GF(2^$n)"))
    return F[to_static(embed_degree(DynNim(d, UInt128(1) << t), n))::F for t in 0:(d - 1)]
end

"`k` uniform random elements of GF(2^d), as elements of `F` (through `DynNim`)."
function random_over(rng::AbstractRNG, ::Type{F}, d::Int, k::Int) where {F}
    n = degree(F)
    mask = d == 128 ? typemax(UInt128) : (UInt128(1) << d) - 1
    return F[to_static(embed_degree(DynNim(d, rand(rng, UInt128) & mask), n))::F for _ in 1:k]
end

"""
    subfield_solve(V, y, d) -> (c, rank)

Solve `V c = y` over GF(2^n) with every `c_j` in GF(2^d): unknown bits u_{jt} with
c_j = Σ_t u_{jt} e_t (`subfield_basis`), equations the n bits of each row. `c === nothing` if no
such solution exists; free variables are zero. `rank` is the rank of the GF(2) system (d N when
the solution is unique).
"""
function subfield_solve(V::AbstractMatrix{F}, y::AbstractVector{F}, d::Int) where {F}
    n = degree(F)
    m, N = size(V)
    e = subfield_basis(F, d)
    Phi = Matrix{Bool}(undef, m * n, d * N)
    Y = Matrix{Bool}(undef, m * n, 1)
    for s in 1:m
        ys = bits(y[s])
        for b in 1:n
            Y[(s - 1) * n + b, 1] = isodd(ys >> (b - 1))
        end
        for j in 1:N, t in 1:d
            v = bits(e[t] * V[s, j])
            col = (j - 1) * d + t
            for b in 1:n
                Phi[(s - 1) * n + b, col] = isodd(v >> (b - 1))
            end
        end
    end
    Θ, r = bit_solve(Phi, Y)
    c = Vector{F}(undef, N)
    for j in 1:N
        acc = zero(F)
        for t in 1:d
            Θ[(j - 1) * d + t, 1] && (acc += e[t])
        end
        c[j] = acc
    end
    return (V * c == y ? c : nothing), r
end

"The fixed class: plain Gaussian elimination over GF(2^n) (H_n). Returns the coefficients or `nothing`."
fixed_solve(V::AbstractMatrix{F}, y::AbstractVector{F}) where {F} = first(field_solve(V, y))

"""
    srm(V, y, ds; unique = false) -> (d, c)

Structural risk minimization over the classes H_d, d in `ds` sorted by size (ascending d): the
first d with a consistent solution (with `unique`: consistent and of full rank d N). Returns
`(0, nothing)` if none.
"""
function srm(V::AbstractMatrix{F}, y::AbstractVector{F}, ds; unique::Bool = false) where {F}
    N = size(V, 2)
    for d in sort(collect(ds))
        c, r = subfield_solve(V, y, d)
        c === nothing && continue
        unique && r < d * N && continue
        return d, c
    end
    return 0, nothing
end

# ------------------------------------------------------------------ F_{2^d}-linear maps

"L(x) = Σ_l a_l x^(2^(d l)) for each entry of `x`."
function linearized_eval(a::AbstractVector{F}, d::Int, x::AbstractVector{F}) where {F}
    return [sum(a[l + 1] * frob(xi, d * l) for l in 0:(length(a) - 1)) for xi in x]
end
frob(x, k::Int) = (for _ in 1:k; x = x * x; end; x)

linearized_features(x::AbstractVector{F}, d::Int) where {F} =
    [frob(x[s], d * l) for s in eachindex(x), l in 0:(degree(F) ÷ d - 1)]

"Coefficients a_l of an F_{2^d}-linear map through the points (x_s, y_s): `(a, rank)` or `(nothing, rank)`."
function linearized_solve(x::AbstractVector{F}, y::AbstractVector{F}, d::Int) where {F}
    return field_solve(linearized_features(x, d), y)
end

"""
    linearized_srm(x, y, ds; unique = false) -> (d, a)

The classes of F_{2^d}-linear maps by size 2^(n · n/d), i.e. from the largest d down; the first
consistent one (with `unique`: also of full rank n/d).
"""
function linearized_srm(x::AbstractVector{F}, y::AbstractVector{F}, ds; unique::Bool = false) where {F}
    n = degree(F)
    for d in sort(collect(ds); rev = true)
        a, r = linearized_solve(x, y, d)
        a === nothing && continue
        unique && r < n ÷ d && continue
        return d, a
    end
    return 0, nothing
end

end
