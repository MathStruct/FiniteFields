# J16: dense univariate polynomials over a binary field. Theory, design and measurements:
# polynomial.md beside this file.

"""
    FieldPoly{F}

A polynomial ``c_0 + c_1 X + \\dots + c_d X^d`` in ``F[X]`` over a binary field `F <: `
[`BinaryFieldElement`](@ref), stored densely as its coefficients, lowest degree first, without
trailing zeros (so the zero polynomial has no coefficients and [`degree`](@ref) `-1`). Immutable
in use: every operation returns a new polynomial.

Constructors: `FieldPoly(c::AbstractVector{F})` (copied), `FieldPoly{F}(c)` for a vector of
integers or elements (converted with `F(x)`), `FieldPoly{F}(x::F)` for a constant.

Operations: `+`, `-`, `*` (also by a scalar of `F`), `^`, evaluation `p(x)` (Horner; `x` may lie in
an extension of `F` where mixed products are defined, as for nimber levels), `p[k]` (the
coefficient of ``X^k``), [`coefficients`](@ref), [`leading_coefficient`](@ref), [`monic`](@ref),
`divrem`, `div`, `rem` (`÷`, `%`), `gcd` (monic), `gcdx` (Bézout), `powermod`.

```jldoctest
julia> p = FieldPoly(GF256[0xca, 0x53, 0x01])
FieldPoly{GF256}(0x01*x^2 + 0x53*x + 0xca)

julia> degree(p), p(GF256(2))
(2, 0x68)
```
"""
struct FieldPoly{F <: BinaryFieldElement}
    coeffs::Vector{F}
    # takes ownership of `v` and trims it in place
    FieldPoly{F}(v::Vector{F}, ::Val{:own}) where {F <: BinaryFieldElement} = new{F}(fp_trim!(v))
end

function fp_trim!(v::Vector)
    while !isempty(v) && iszero(@inbounds v[end])
        pop!(v)
    end
    return v
end

fp_own(v::Vector{F}) where {F} = FieldPoly{F}(v, Val(:own))
fp_conv(::Type{F}, x::F) where {F} = x
fp_conv(::Type{F}, x) where {F} = F(x)

FieldPoly(c::AbstractVector{F}) where {F <: BinaryFieldElement} = fp_own(collect(F, c))
FieldPoly{F}(c::AbstractVector) where {F <: BinaryFieldElement} = fp_own(F[fp_conv(F, x) for x in c])
FieldPoly{F}(x::F) where {F <: BinaryFieldElement} = fp_own(F[x])

"""
    coefficients(p::FieldPoly{F}) -> Vector{F}

A copy of the coefficients of `p`, lowest degree first, without trailing zeros (empty for the zero
polynomial).
"""
coefficients(p::FieldPoly) = copy(p.coeffs)

"""
    leading_coefficient(p::FieldPoly{F}) -> F

The coefficient of ``X^{\\deg p}``; zero for the zero polynomial.
"""
leading_coefficient(p::FieldPoly{F}) where {F} = isempty(p.coeffs) ? zero(F) : p.coeffs[end]

"""
    monic(p::FieldPoly) -> FieldPoly

`p` divided by its leading coefficient (the zero polynomial stays zero): the normalised
representative of `p` up to units, the one `gcd` returns.
"""
function monic end

"""
    degree(p::FieldPoly) -> Int

The degree of the polynomial `p`, `-1` for the zero polynomial (mathlib's `natDegree` is 0 there and
its `degree` is ``\\bot``). Not to be confused with `degree(F)`, the degree of the field over
``\\mathbb{F}_2``.
"""
degree(p::FieldPoly) = length(p.coeffs) - 1

Base.eltype(::Type{FieldPoly{F}}) where {F} = F
Base.zero(::Type{FieldPoly{F}}) where {F} = fp_own(F[])
Base.one(::Type{FieldPoly{F}}) where {F} = fp_own(F[one(F)])
Base.zero(::FieldPoly{F}) where {F} = zero(FieldPoly{F})
Base.one(::FieldPoly{F}) where {F} = one(FieldPoly{F})
Base.iszero(p::FieldPoly) = isempty(p.coeffs)
Base.isone(p::FieldPoly) = length(p.coeffs) == 1 && isone(p.coeffs[1])
Base.:(==)(p::FieldPoly{F}, q::FieldPoly{F}) where {F} = p.coeffs == q.coeffs
Base.hash(p::FieldPoly, h::UInt) = hash(p.coeffs, hash(:FieldPoly, h))
Base.copy(p::FieldPoly) = p                                   # immutable in use

function Base.getindex(p::FieldPoly{F}, k::Integer) where {F}
    k < 0 && throw(BoundsError(p, k))
    return k < length(p.coeffs) ? p.coeffs[k + 1] : zero(F)
end

# Number of products sharing one multiplier. Reduction omits the leading term.
fp_cutoff(::Type) = typemax(Int)
fp_cutoff(::Type{GF2_64}) = 192
fp_cutoff(::Type{GF2_128}) = 384

fp_workspace(::Type, n) = nothing
function fp_workspace(::Type{F}, n) where {F <: Union{GF2_64, GF2_128}}
    n < fp_cutoff(F) && return nothing
    T = storagetype(F)
    return Matrix{T}(undef, 256, sizeof(T))
end

# Rebuild MulBy's byte tables in the same buffer for each nonzero row.
function fp_addrow!(out, offset, c::F, b, n, tab) where {F}
    if tab === nothing || n < fp_cutoff(F)
        @inbounds for j in 1:n
            out[offset + j] += c * b[j]
        end
    else
        mulby_tables!(tab, c)
        @inbounds for j in 1:n
            out[offset + j] += unsafe_frombits(F, apply_bytes(tab, bits(b[j])))
        end
    end
    return nothing
end

@stable default_mode = "error" begin
    function Base.:+(p::FieldPoly{F}, q::FieldPoly{F}) where {F}
        a, b = length(p.coeffs) >= length(q.coeffs) ? (p.coeffs, q.coeffs) : (q.coeffs, p.coeffs)
        c = copy(a)
        @inbounds for i in eachindex(b)
            c[i] += b[i]
        end
        return fp_own(c)
    end
    Base.:-(p::FieldPoly{F}, q::FieldPoly{F}) where {F} = p + q        # characteristic 2
    Base.:-(p::FieldPoly) = p

    function Base.:*(p::FieldPoly{F}, q::FieldPoly{F}) where {F}
        (iszero(p) || iszero(q)) && return zero(FieldPoly{F})
        a, b = p.coeffs, q.coeffs
        if length(a) > length(b) && length(a) >= fp_cutoff(F)
            a, b = b, a
        end
        tab = fp_workspace(F, length(b))
        c = fill(zero(F), length(a) + length(b) - 1)
        @inbounds for i in eachindex(a)
            ai = a[i]
            iszero(ai) && continue
            fp_addrow!(c, i - 1, ai, b, length(b), tab)
        end
        return fp_own(c)                     # no zero divisors: the leading term is nonzero
    end
    Base.:*(λ::F, p::FieldPoly{F}) where {F} = fp_own(F[λ * c for c in p.coeffs])
    Base.:*(p::FieldPoly{F}, λ::F) where {F} = λ * p

    function monic(p::FieldPoly{F}) where {F}
        iszero(p) && return p
        l = p.coeffs[end]
        isone(l) && return p
        c = inv(l)
        return fp_own(F[c * x for x in p.coeffs])
    end

    # Horner. With x in the coefficient field the result is in F; otherwise in the type of
    # zero(F) * x (nimber levels multiply across levels).
    function (p::FieldPoly{F})(x::F) where {F}
        r = zero(F)
        @inbounds for i in length(p.coeffs):-1:1
            r = r * x + p.coeffs[i]
        end
        return r
    end

    # Reduce r modulo b (trimmed, nonempty) in place; `linv` the inverse of b's leading
    # coefficient. Afterwards length(r) < length(b) and r is trimmed. If q is given, the quotient
    # coefficients are stored in it (length(r) - length(b) + 1 entries, set beforehand).
    function fp_rem!(r::Vector{F}, b::Vector{F}, linv::F, q::Union{Nothing, Vector{F}} = nothing,
                     tab = fp_workspace(F, length(b) - 1)) where {F}
        db = length(b) - 1
        monicb = isone(linv)
        @inbounds for i in (length(r) - 1):-1:db
            c = r[i + 1]
            iszero(c) && continue
            monicb || (c *= linv)
            q === nothing || (q[i - db + 1] = c)
            fp_addrow!(r, i - db, c, b, db, tab)
            r[i + 1] = zero(F)
        end
        resize!(r, min(length(r), db))
        return fp_trim!(r)
    end

    function Base.divrem(a::FieldPoly{F}, b::FieldPoly{F}) where {F}
        iszero(b) && throw(DivideError())
        degree(a) < degree(b) && return zero(FieldPoly{F}), a
        q = fill(zero(F), degree(a) - degree(b) + 1)
        r = fp_rem!(copy(a.coeffs), b.coeffs, inv(b.coeffs[end]), q)
        return fp_own(q), fp_own(r)
    end

    function Base.rem(a::FieldPoly{F}, b::FieldPoly{F}) where {F}
        iszero(b) && throw(DivideError())
        degree(a) < degree(b) && return a
        return fp_own(fp_rem!(copy(a.coeffs), b.coeffs, inv(b.coeffs[end])))
    end

    # Euclid on two coefficient buffers, reduced in place; the result made monic.
    function Base.gcd(a::FieldPoly{F}, b::FieldPoly{F}) where {F}
        x, y = copy(a.coeffs), copy(b.coeffs)
        tab = fp_workspace(F, min(degree(a), degree(b)))
        while !isempty(y)
            fp_rem!(x, y, inv(y[end]), nothing, tab)
            x, y = y, x
        end
        isempty(x) && return zero(FieldPoly{F})
        c = inv(x[end])
        isone(c) || (x .*= c)
        return fp_own(x)
    end

    # The extended Euclidean algorithm: (g, s, t) with g = s a + t b, g = gcd(a, b) monic, and
    # (0, 1, 0) for a = b = 0 (as Base.gcdx(0, 0)).
    function Base.gcdx(a::FieldPoly{F}, b::FieldPoly{F}) where {F}
        r0, r1 = a, b
        s0, s1 = one(FieldPoly{F}), zero(FieldPoly{F})
        t0, t1 = zero(FieldPoly{F}), one(FieldPoly{F})
        while !iszero(r1)
            q, r = divrem(r0, r1)
            r0, r1 = r1, r
            s0, s1 = s1, s0 - q * s1
            t0, t1 = t1, t0 - q * t1
        end
        iszero(r0) && return r0, s0, t0
        c = inv(r0.coeffs[end])
        return c * r0, c * s0, c * t0
    end
end

Base.div(a::FieldPoly{F}, b::FieldPoly{F}) where {F} = divrem(a, b)[1]

# Evaluation at an element of another field (an extension where F * G is defined).
function (p::FieldPoly{F})(x) where {F}
    r = zero(F) * x
    for i in length(p.coeffs):-1:1
        r = r * x + p.coeffs[i]
    end
    return r
end

function Base.:^(p::FieldPoly{F}, k::Integer) where {F}
    k < 0 && throw(DomainError(k, "negative powers of a polynomial"))
    r, b = one(FieldPoly{F}), p
    while k > 0
        isodd(k) && (r = r * b)
        k >>= 1
        k > 0 && (b = b * b)
    end
    return r
end

"""
    powermod(p::FieldPoly, k::Integer, m::FieldPoly) -> FieldPoly

``p^k \\bmod m`` by square-and-multiply, reducing after every product; `k` may be a `BigInt` (for
``X^{2^n} \\bmod f`` with large ``n``). `k ≥ 0`.
"""
function Base.powermod(p::FieldPoly{F}, k::Integer, m::FieldPoly{F}) where {F}
    k < 0 && throw(DomainError(k, "negative powers of a polynomial"))
    r = rem(one(FieldPoly{F}), m)
    b = rem(p, m)
    for i in (ndigits(k; base = 2) - 1):-1:0
        r = rem(r * r, m)
        isodd(k >> i) && (r = rem(r * b, m))
    end
    return r
end

# Printing: highest degree first, every coefficient in hexadecimal (as elements print).
function Base.print(io::IO, p::FieldPoly)
    if iszero(p)
        print(io, "0")
        return nothing
    end
    first = true
    for k in degree(p):-1:0
        c = p.coeffs[k + 1]
        iszero(c) && continue
        first || print(io, " + ")
        first = false
        print(io, c)
        k >= 1 && print(io, "*x")
        k >= 2 && print(io, "^", k)
    end
    return nothing
end

function Base.show(io::IO, p::FieldPoly{F}) where {F}
    print(io, "FieldPoly{", F, "}(", p, ")")
    return nothing
end
