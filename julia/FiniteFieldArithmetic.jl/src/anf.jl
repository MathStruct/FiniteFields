# J15: the algebraic normal form (Möbius transform) and the algebraic degree over F_2. Theory,
# limits and measurements: anf.md beside this file.

"""
    anf!(v::AbstractVector{<:Unsigned}) -> v

The Möbius transform over ``\\mathbb{F}_2``, in place: for `v[x + 1] = f(x)`, a table of a
function ``\\mathbb{F}_2^n \\to \\mathbb{F}_2^m`` with the `m` output bits packed into one
unsigned integer, afterwards `v[u + 1]` ``= a_u = \\sum_{x \\subseteq u} f(x)``, the coefficients
of the algebraic normal form ``f(x) = \\sum_u a_u \\prod_{i \\in u} x_i``, all output bits at once.
`length(v)` must be a power of two, ``2^n``. ``n 2^{n-1}`` XORs (the butterfly); the transform is
an involution, so applying it again gives the values back.

```jldoctest
julia> anf!(UInt8[0, 1, 1, 0])     # x₀ + x₁
4-element Vector{UInt8}:
 0x00
 0x01
 0x01
 0x00
```
"""
function anf! end

"""
    anf(f, F) -> Vector

The coefficients of the algebraic normal form of ``f : F \\to G``, ``F = \\mathbb{F}_{2^n}``, read
through the bit encodings: [`anf!`](@ref) applied to the table of `f` over [`elements`](@ref)`(F)`.
Entry `u + 1` holds ``a_u``: bit `i` set when the monomial ``\\prod_{j \\in u} x_j`` occurs in
output bit `i`. `f` may return a `BinaryFieldElement` (its `bits`), a `Bool` or an `Unsigned`.

Exhaustive, ``2^n`` evaluations and ``n 2^{n-1}`` XORs: a diagnostic, limited to ``n \\le 20``
(an `ArgumentError` above), not a hot path.
"""
function anf end

"""
    algebraic_degrees(f, F) -> Vector{Int}
    algebraic_degrees(coeffs::AbstractVector{<:Unsigned}, m) -> Vector{Int}

The algebraic degree over ``\\mathbb{F}_2`` of each output bit of `f` (as for [`anf`](@ref)), or
of a coefficient table from [`anf!`](@ref) with `m` output bits: the largest ``|u|`` with
``a_u \\ne 0`` in that bit, and `-1` for an output bit that is identically zero. The number of
output bits is `degree(G)` for a field `G`, 1 for `Bool`, and the bit width for an `Unsigned`.
The degree does not depend on the bases: an ``\\mathbb{F}_2``-affine bijection before or after
`f` changes the degrees of single output bits but not their maximum, [`algebraic_degree`](@ref).
"""
function algebraic_degrees end

"""
    algebraic_degree(f, F) -> Int

The algebraic degree of ``f : \\mathbb{F}_{2^n} \\to G`` over ``\\mathbb{F}_2``: the maximum of
[`algebraic_degrees`](@ref), `-1` for the zero function. For a power map ``x \\mapsto x^e``,
``1 \\le e \\le 2^n - 2``, it is the binary weight of ``e`` (so 2 for ``x^3``, ``n - 1`` for the
inversion ``x^{2^n - 2}``). Exhaustive; ``n \\le 20``.

```jldoctest
julia> algebraic_degree(x -> iszero(x) ? x : inv(x), GF256)
7
```
"""
function algebraic_degree end

@stable default_mode = "error" begin
    function anf!(v::AbstractVector{T}) where {T <: Unsigned}
        N = length(v)
        ispow2(N) || throw(ArgumentError("the table length $N is not a power of two"))
        o = firstindex(v) - 1
        h = 1
        @inbounds while h < N
            for i in 0:(2h):(N - 1), j in (i + 1):(i + h)
                v[o + j + h] ⊻= v[o + j]
            end
            h <<= 1
        end
        return v
    end

    function algebraic_degrees(coeffs::AbstractVector{T}, m::Integer) where {T <: Unsigned}
        degs = fill(-1, Int(m))
        for (k, c) in enumerate(coeffs)
            w = count_ones(k - 1)
            while !iszero(c)
                i = trailing_zeros(c) + 1
                i <= m && (degs[i] = max(degs[i], w))
                c &= c - one(T)
            end
        end
        return degs
    end
end

anf_bits(y::BinaryFieldElement) = bits(y)
anf_bits(y::Bool) = UInt8(y)
anf_bits(y::Unsigned) = y
anf_width(y::BinaryFieldElement) = degree(typeof(y))
anf_width(::Bool) = 1
anf_width(y::Unsigned) = 8 * sizeof(y)

function anf_check(::Type{F}) where {F}
    n = degree(F)
    n <= 20 || throw(ArgumentError("GF(2^$n) has 2^$n elements: the ANF is exhaustive, limited to n ≤ 20"))
    return n
end

function anf(f, ::Type{F}) where {F <: BinaryFieldElement}
    anf_check(F)
    return anf!([anf_bits(f(x)) for x in elements(F)])
end

function algebraic_degrees(f, ::Type{F}) where {F <: BinaryFieldElement}
    anf_check(F)
    return algebraic_degrees(anf(f, F), anf_width(f(zero(F))))
end

algebraic_degree(f, ::Type{F}) where {F <: BinaryFieldElement} = maximum(algebraic_degrees(f, F))
