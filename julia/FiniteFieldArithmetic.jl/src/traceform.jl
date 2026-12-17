# J12: trace and norm, absolute and relative, for every representation. Theory, design and
# measurements: traceform.md beside this file.

"""
    field_trace(x) -> GF2
    field_trace(E, x) -> E
    field_trace(x::DynNim, d = 1) -> DynNim

The trace ``\\mathrm{Tr}_{F/E}(x) = \\sum_{i < k} x^{2^{di}}`` of `x` in ``F = \\mathbb{F}_{2^n}``
down to the subfield ``E = \\mathbb{F}_{2^d}``, ``k = n/d``, returned as an element of `E`
(without `E`: the absolute trace, ``E = \\mathbb{F}_2``, as a [`GF2`](@ref)).

`E` is a type whose standard inclusion into `typeof(x)` exists ([`embed`](@ref)): a nimber level
below a nimber level or a rank-encoded field, [`nim_field`](@ref)`(d)` below `nim_field(n)`, a
Conway field below a Conway field, and the mixtures `embed` supports. ``E = \\mathbb{F}_2`` and
``E = F`` work for every field, also [`GF256_AES`](@ref) and [`GF2_128_GHASH`](@ref); other
subfields of those throw an `ArgumentError`, as `embed` does. For [`DynNim`](@ref) the subfield is
given by its degree `d`.

The trace is ``\\mathbb{F}_2``-linear: the absolute one is the parity of `bits(x) & mask`, the
relative one a byte-table map, both built once per pair of fields.

The name avoids `LinearAlgebra.tr` (the trace of a matrix).

```jldoctest
julia> field_trace(GF256(0x80))
0x1 ∈ GF(2)

julia> field_trace(GF16, GF2_64(0x1b))     # 0x1b ∈ GF(2^8): Tr(a) = (64/4) a = 0
0x0 ∈ GF(2^4)
```
"""
function field_trace end

"""
    field_norm(x) -> GF2
    field_norm(E, x) -> E
    field_norm(x::DynNim, d = 1) -> DynNim

The norm ``N_{F/E}(x) = \\prod_{i < k} x^{2^{di}} = x^{(2^n - 1)/(2^d - 1)}`` of `x` in
``F = \\mathbb{F}_{2^n}`` down to ``E = \\mathbb{F}_{2^d}``, ``k = n/d``, returned as an element
of `E`; the fields as for [`field_trace`](@ref). The absolute norm is ``x^{2^n - 1}``: `GF2(1)`
for ``x \\ne 0``.

Computed by an Itoh–Tsujii-shaped addition chain on ``k``: with
``\\gamma_j = \\prod_{i < j} x^{2^{di}}``, ``\\gamma_{2j} = \\gamma_j^{2^{dj}}\\gamma_j`` and
``\\gamma_{j+1} = \\gamma_j^{2^d} x``, the Frobenius powers as byte tables; about
``2\\log_2 k`` products, not ``k - 1``.

The name avoids `LinearAlgebra.norm`.

```jldoctest
julia> field_norm(GF16, GF2_64(0x1234))
0xf ∈ GF(2^4)
```
"""
function field_norm end

# --- The inclusion E → F, read backwards -------------------------------------------------------

top_bit(r::UInt128) = 127 - leading_zeros(r)

# A linear left inverse of the standard inclusion ι = embed(F, ·) : E → F, as the images of the
# unit vectors of F (in storagetype(F), padded to its width). Reduced row echelon form of the
# columns ι(e_i): each row (value in F, coordinates in E) has a pivot bit that is zero in every
# other row, so a value in ι(E) is the XOR of the rows whose pivot bits it has, and its
# coordinates the XOR of theirs. Off ι(E) the map is some linear extension (unused).
function restriction_images(::Type{E}, ::Type{F}) where {E <: BinaryFieldElement, F <: BinaryFieldElement}
    T, S = storagetype(F), storagetype(E)
    rows = Tuple{UInt128, UInt128}[]
    for i in 0:(degree(E) - 1)
        r = UInt128(bits(embed(F, unsafe_frombits(E, one(S) << i))))
        c = UInt128(1) << i
        for (q, qc) in rows
            isodd(r >> top_bit(q)) && (r ⊻= q; c ⊻= qc)
        end
        iszero(r) && error("the inclusion of $E into $F is not injective")
        p = top_bit(r)
        rows = [(isodd(q >> p) ? (q ⊻ r, qc ⊻ c) : (q, qc)) for (q, qc) in rows]
        push!(rows, (r, c))
    end
    img = zeros(T, 8 * sizeof(T))
    for (r, c) in rows
        img[top_bit(r) + 1] = c % T
    end
    return img
end

# The linear map with the given images of the unit vectors, applied to v (cold: table building).
apply_images(img::Vector{T}, v::T) where {T} =
    foldl((acc, i) -> isodd(v >> (i - 1)) ? acc ⊻ img[i] : acc, eachindex(img); init = zero(T))

# The definitions in F, by squaring (cold: table building and the absolute-trace mask).
function conjugate_sum(x::F, d::Int) where {F}
    y, s = x, x
    for _ in 2:(degree(F) ÷ d)
        for _ in 1:d
            y = y * y
        end
        s += y
    end
    return s
end

# Why E is not a subfield of F with a standard inclusion, or `nothing`.
function subfield_error(::Type{E}, ::Type{F}) where {E, F}
    degree(F) % degree(E) == 0 ||
        return ArgumentError("GF(2^$(degree(E))) is not a subfield of GF(2^$(degree(F))): $(degree(E)) ∤ $(degree(F))")
    try
        embed(F, one(E))
    catch e
        e isa ArgumentError || rethrow()
        return ArgumentError("no standard inclusion of $E into $F, so no trace or norm onto it: $(e.msg)")
    end
    return nothing
end

# y ∈ ι(E) ⊂ F as an element of E. Nimber levels are nested as integers: truncation.
@generated function restrict_to(::Type{E}, y::F) where {E <: BinaryFieldElement, F <: BinaryFieldElement}
    E === F && return :(y)
    S = storagetype(E)
    E <: Nimber && F <: Nimber && return :(unsafe_frombits($E, bits(y) % $S))
    tab = byte_tables(restriction_images(E, F))
    return :(unsafe_frombits($E, apply_bytes($tab, bits(y)) % $S))
end

# --- Static representations -----------------------------------------------------------------------

# Tr_{F/F_2}(x) = parity of bits(x) & mask, mask bit i = Tr(e_i) (the trace is F_2-linear).
@generated function absolute_trace(x::F) where {F <: BinaryFieldElement}
    T = storagetype(F)
    mask = zero(T)
    for i in 0:(degree(F) - 1)
        t = conjugate_sum(unsafe_frombits(F, one(T) << i), 1)
        isone(t) ? (mask |= one(T) << i) : (iszero(t) || error("absolute trace of $F not in F_2"))
    end
    return :(unsafe_frombits(GF2, UInt8(isodd(count_ones(bits(x) & $mask)))))
end

@generated function relative_trace(::Type{E}, x::F) where {E <: BinaryFieldElement, F <: BinaryFieldElement}
    E === F && return :(x)
    E === GF2 && return :(absolute_trace(x))
    err = subfield_error(E, F)
    err === nothing || return :(throw($err))
    T, S = storagetype(F), storagetype(E)
    L = restriction_images(E, F)
    img = zeros(T, 8 * sizeof(T))
    for i in 0:(degree(F) - 1)
        img[i + 1] = apply_images(L, bits(conjugate_sum(unsafe_frombits(F, one(T) << i), degree(E))))
    end
    tab = byte_tables(img)
    return :(unsafe_frombits($E, apply_bytes($tab, bits(x)) % $S))
end

# γ_k = Π_{i<k} x^(2^(d i)) by γ_{2j} = γ_j^(2^(d j)) γ_j, γ_{j+1} = γ_j^(2^d) x, unrolled at
# compile time with the Frobenius tables as constants (as `itoh_tsujii`, inversion.jl).
@generated function relative_norm(::Type{E}, x::F) where {E <: BinaryFieldElement, F <: BinaryFieldElement}
    E === F && return :(x)
    E === GF2 && return :(unsafe_frombits(GF2, UInt8(!iszero(x))))
    err = subfield_error(E, F)
    err === nothing || return :(throw($err))
    d = degree(E)
    k = degree(F) ÷ d
    body = Expr(:block, :(γ = x))
    j = 1
    for i in (8 * sizeof(Int) - leading_zeros(k) - 2):-1:0
        t = frobenius_table(F, d * j)
        push!(body.args, :(γ = unsafe_frombits($F, apply_bytes($t, bits(γ))) * γ))
        j *= 2
        if isodd(k >> i)
            t1 = frobenius_table(F, d)
            push!(body.args, :(γ = unsafe_frombits($F, apply_bytes($t1, bits(γ))) * x))
            j += 1
        end
    end
    push!(body.args, :(return restrict_to($E, γ)))
    return body
end

@stable default_mode = "error" begin
    field_trace(x::BinaryFieldElement) = absolute_trace(x)
    field_norm(x::BinaryFieldElement) = unsafe_frombits(GF2, UInt8(!iszero(x)))
end
# Outside `@stable`, like `embed(::Type{Q}, x)`: DispatchDoctor's check sees a `Type` argument as
# `DataType` and reports a false instability. Their stability is checked by JET (test/jet.jl).
field_trace(::Type{E}, x::BinaryFieldElement) where {E <: BinaryFieldElement} = relative_trace(E, x)
field_norm(::Type{E}, x::BinaryFieldElement) where {E <: BinaryFieldElement} = relative_norm(E, x)

# --- DynNim ---------------------------------------------------------------------------------------

function check_subdegree(x::DynNim, d::Integer)
    L = nim_degree(x)
    (d >= 1 && L % d == 0) ||
        throw(ArgumentError("GF(2^$d) is not a subfield of GF(2^$L): no trace or norm onto it"))
    return nothing
end

# s ∈ F_{2^d} ⊂ F_{2^L} as an element of degree d (the projection of `reduce_degree`).
dyn_restrict(s::DynNim{W}, d::Int) where {W} =
    DynNim{W}(UInt16(d), apply_map(pair_map(dynstate(Val(W)), 3, d, nim_degree(s)), s.r), Val(:unchecked))

function dyn_frobenius(x::DynNim, s::Int)
    for _ in 1:s
        x = frobenius(x)
    end
    return x
end

function field_trace(x::DynNim{W}, d::Integer) where {W}
    check_subdegree(x, d)
    L = nim_degree(x)
    d == L && return x
    y, s = x, x
    for _ in 2:(L ÷ d)
        y = dyn_frobenius(y, Int(d))
        s += y
    end
    return dyn_restrict(s, Int(d))
end

function field_norm(x::DynNim{W}, d::Integer) where {W}
    check_subdegree(x, d)
    L = nim_degree(x)
    d == L && return x
    d == 1 && return DynNim{W}(0x0001, ntuple(i -> UInt64(i == 1 && !iszero(x)), Val(W)), Val(:unchecked))
    k = L ÷ Int(d)
    γ, j = x, 1
    for i in (8 * sizeof(Int) - leading_zeros(k) - 2):-1:0
        γ, j = dyn_frobenius(γ, Int(d) * j) * γ, 2j
        if isodd(k >> i)
            γ, j = dyn_frobenius(γ, Int(d)) * x, j + 1
        end
    end
    return dyn_restrict(γ, Int(d))
end

field_trace(x::DynNim) = field_trace(x, 1)
field_norm(x::DynNim) = field_norm(x, 1)
