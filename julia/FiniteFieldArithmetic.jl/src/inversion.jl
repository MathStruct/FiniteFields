# J3: inversion strategies for every representation — Fermat (square and multiply), Itoh–Tsujii
# (an addition chain with Frobenius powers as byte tables), extended Euclid (branch-free MSB
# conditional-swap in a polynomial basis, with 64-bit phase splitting at N > 64) — plus direct
# division without a separate inverse (`divide(s, x, y)`, and `/` for PolyElement) and bulk
# inversion by Montgomery's trick (`batch_inv`, `batch_inv!`, and `inv.(a)`).
# Theory and measurements: inversion.md beside this file.

"""
    InvStrategy

How [`inverse`](@ref) computes ``a^{-1}``, independently of the representation:
[`Fermat`](@ref), [`ItohTsujii`](@ref), [`Euclid`](@ref). (The multiplication strategies,
[`MulStrategy`](@ref), also invert nimbers, by the norm recursion.) `inv` uses
[`default_inv_strategy`](@ref).
"""
abstract type InvStrategy end

"""
    Fermat()

``a^{-1} = a^{2^n - 2}`` by square-and-multiply with `*`: about ``2n`` products. The reference
strategy, for any field.
"""
struct Fermat <: InvStrategy end

"""
    ItohTsujii()

Itoh–Tsujii: ``a^{-1} = (a^{2^{n-1} - 1})^2``, with ``\\beta_k = a^{2^k - 1}`` built along the
binary expansion of ``n - 1`` by ``\\beta_{2k} = \\beta_k^{2^k}\\,\\beta_k`` and
``\\beta_{2k+1} = \\beta_{2k}^2\\,a``. The Frobenius powers ``x \\mapsto x^{2^k}`` are
``\\mathbb{F}_2``-linear in any basis and applied as byte tables, built once per field at
compile time; so the cost is about ``2\\log_2 n`` table maps and products, for nimbers and
polynomial bases alike.
"""
struct ItohTsujii <: InvStrategy end

"""
    Euclid()

The extended Euclidean algorithm on the modulus ``f`` and ``a`` in a polynomial basis
``\\mathbb{F}_2[x]/(f)``, implemented as a single loop with branch-free conditional swaps
(about ``n`` iterations on average; for ``n > 64``, split into phases so 64-bit halves use
native `UInt64` shifts and `lzcnt`). Also provides direct division `divide(Euclid(), x, y)`
started at ``s_1 = x`` (unreduced in a single wider register with one final reduction for
``n \\le 64``, branch-free LSB divsteps in `UInt128` for ``65 \\le n \\le 128``). For
[`PolyElement`](@ref) directly; for nimbers from GF(2^16) up through the polynomial basis of
[`CLMul`](@ref) (below that as [`MulTable`](@ref)); for [`Nim`](@ref) through its internal
polynomial basis.
"""
struct Euclid <: InvStrategy end

# Masked left shift: callers guarantee 0 ≤ k < 8*sizeof(T), letting LLVM omit range checks.
@inline fast_shl(x::T, k::Int) where {T <: Unsigned} =
    x << (unsigned(k) & unsigned(8 * sizeof(T) - 1))

# --- Faster Euclid for inversion: single-loop branch-free MSB conditional-swap ----------------

# Inverse of a ≠ 0 modulo f = x^N + low (irreducible), 1 ≤ N ≤ 64, computed in UInt64.
# Invariant: s0 * a ≡ u (mod f), s1 * a ≡ v (mod f), deg(s0) + deg(v) ≤ N, deg(s1) + deg(u) ≤ N.
# The first step removes x^N of f; thereafter u, v, s0, s1 all have degree < N ≤ 64.
@inline function euclid_msb64(a::UInt64, ::Val{N}, low::UInt64) where {N}
    isone(a) && return UInt64(1)
    mask = N == 64 ? typemax(UInt64) : (UInt64(1) << N) - UInt64(1)
    lza = leading_zeros(a)
    sh = N - (63 - lza)
    u = (low ⊻ fast_shl(a, sh)) & mask
    v = a
    s0 = fast_shl(UInt64(1), sh)
    s1 = UInt64(1)
    lz0 = leading_zeros(u)
    lz1 = lza
    while u > UInt64(1)
        swap = lz0 > lz1
        u, v = ifelse(swap, v, u), ifelse(swap, u, v)
        s0, s1 = ifelse(swap, s1, s0), ifelse(swap, s0, s1)
        lz0, lz1 = ifelse(swap, lz1, lz0), ifelse(swap, lz0, lz1)
        k = lz1 - lz0
        u ⊻= fast_shl(v, k)
        s0 ⊻= fast_shl(s1, k)
        lz0 = leading_zeros(u)
    end
    isone(u) || throw(ArgumentError("Euclid: the modulus is not irreducible"))
    return s0
end

# Inverse of a ≠ 0 modulo f = x^N + low (irreducible), 65 ≤ N ≤ 128, in three phases:
# - Phase 1: min(deg(u), deg(v)) ≥ N - 63 (lz ≤ 190 - N), so deg(s0), deg(s1) ≤ 63 (UInt64).
# - Phase 2: (u | v) ≥ 2^64, full UInt128.
# - Phase 3: u, v < 2^64, so u and v run in native UInt64 while s0, s1 stay UInt128.
@inline function euclid_msb128(a::UInt128, ::Val{N}, low::UInt128) where {N}
    isone(a) && return UInt128(1)
    mask = N == 128 ? typemax(UInt128) : (UInt128(1) << N) - UInt128(1)
    lza = leading_zeros(a)
    sh = N - (127 - lza)
    u = (low ⊻ fast_shl(a, sh)) & mask
    v = a
    lz0 = leading_zeros(u)
    lz1 = lza
    hi_thresh = UInt128(1) << 64
    lz_lim = 190 - N
    if u > UInt128(1) && (u | v) >= hi_thresh && lz0 <= lz_lim && lz1 <= lz_lim
        s0_64 = fast_shl(UInt64(1), sh)
        s1_64 = UInt64(1)
        while u > UInt128(1) && (u | v) >= hi_thresh && lz0 <= lz_lim && lz1 <= lz_lim
            swap = lz0 > lz1
            u, v = ifelse(swap, v, u), ifelse(swap, u, v)
            s0_64, s1_64 = ifelse(swap, s1_64, s0_64), ifelse(swap, s0_64, s1_64)
            lz0, lz1 = ifelse(swap, lz1, lz0), ifelse(swap, lz0, lz1)
            k = lz1 - lz0
            u ⊻= fast_shl(v, k)
            s0_64 ⊻= fast_shl(s1_64, k)
            lz0 = leading_zeros(u)
        end
        s0 = UInt128(s0_64)
        s1 = UInt128(s1_64)
    else
        s0 = fast_shl(UInt128(1), sh)
        s1 = UInt128(1)
    end
    while u > UInt128(1) && (u | v) >= hi_thresh
        swap = lz0 > lz1
        u, v = ifelse(swap, v, u), ifelse(swap, u, v)
        s0, s1 = ifelse(swap, s1, s0), ifelse(swap, s0, s1)
        lz0, lz1 = ifelse(swap, lz1, lz0), ifelse(swap, lz0, lz1)
        k = lz1 - lz0
        u ⊻= fast_shl(v, k)
        s0 ⊻= fast_shl(s1, k)
        lz0 = leading_zeros(u)
    end
    if u <= UInt128(1)
        isone(u) || throw(ArgumentError("Euclid: the modulus is not irreducible"))
        return s0
    end
    u64 = u % UInt64
    v64 = v % UInt64
    lz0_64 = leading_zeros(u64)
    lz1_64 = leading_zeros(v64)
    while u64 > UInt64(1)
        swap = lz0_64 > lz1_64
        u64, v64 = ifelse(swap, v64, u64), ifelse(swap, u64, v64)
        s0, s1 = ifelse(swap, s1, s0), ifelse(swap, s0, s1)
        lz0_64, lz1_64 = ifelse(swap, lz1_64, lz0_64), ifelse(swap, lz0_64, lz1_64)
        k = lz1_64 - lz0_64
        u64 ⊻= fast_shl(v64, k)
        s0 ⊻= fast_shl(s1, k)
        lz0_64 = leading_zeros(u64)
    end
    isone(u64) || throw(ArgumentError("Euclid: the modulus is not irreducible"))
    return s0
end

@inline euclid_inv_bits(a::T, vN::Val{N}, low::T) where {T <: Union{UInt8, UInt16, UInt32, UInt64}, N} =
    euclid_msb64(UInt64(a), vN, UInt64(low)) % T
@inline euclid_inv_bits(a::UInt128, vN::Val{N}, low::UInt128) where {N} =
    euclid_msb128(a, vN, low)

# --- Direct division by Euclid (started at s1 = x, no separate inverse) -----------------------

# Unreduced MSB Euclid started at s1 = x for N ≤ 64: returns s0 with deg(s0) ≤ 2N - 2
# satisfying s0 * y ≡ x (mod x^N + low). S is UInt64 for N ≤ 32 and UInt128 for 33 ≤ N ≤ 64.
@inline function euclid_msb_div_unred(x::S, y::UInt64, ::Val{N}, low::UInt64) where {S <: Union{UInt64, UInt128}, N}
    mask = N == 64 ? typemax(UInt64) : (UInt64(1) << N) - UInt64(1)
    lzy = leading_zeros(y)
    sh = N - (63 - lzy)
    u = (low ⊻ fast_shl(y, sh)) & mask
    v = y
    s0 = fast_shl(x, sh)
    s1 = x
    lz0 = leading_zeros(u)
    lz1 = lzy
    while u > UInt64(1)
        swap = lz0 > lz1
        u, v = ifelse(swap, v, u), ifelse(swap, u, v)
        s0, s1 = ifelse(swap, s1, s0), ifelse(swap, s0, s1)
        lz0, lz1 = ifelse(swap, lz1, lz0), ifelse(swap, lz0, lz1)
        k = lz1 - lz0
        u ⊻= fast_shl(v, k)
        s0 ⊻= fast_shl(s1, k)
        lz0 = leading_zeros(u)
    end
    isone(u) || throw(ArgumentError("Euclid: the modulus is not irreducible"))
    return s0
end

# Exact shift-XOR reduction of p (deg < 2N) modulo f = x^N + low, for 1 ≤ N ≤ 64.
@inline function poly_rem_bits(p::U, ::Val{N}, low::U) where {U <: Union{UInt64, UInt128}, N}
    W = 8 * sizeof(U)
    while true
        d = W - 1 - leading_zeros(p)
        d < N && return p
        p = (p ⊻ fast_shl(one(U), d)) ⊻ fast_shl(low, d - N)
    end
end

# Branch-free LSB Bernstein–Yang divsteps over F_2[x] for direct division x / y mod f
# strictly in T (no wider integer; used for 65 ≤ N ≤ 128).
# Invariant: s0 * y0 ≡ a * f (mod f_mod), s1 * y0 ≡ a * g (mod f_mod), with f(0) = 1.
@inline function euclid_divsteps_bits(x::T, y::T, ::Val{N}, low::T) where {T <: Unsigned, N}
    iszero(x) && return zero(T)
    isone(y) && return x
    N == 1 && return x
    isodd(low) || throw(ArgumentError("Euclid: the modulus is not irreducible"))
    f_div_x = (low >> 1) | (one(T) << (N - 1))
    t = trailing_zeros(y)
    y0 = y >> t
    a = x
    for _ in 1:t
        a = (a >> 1) ⊻ (-T(a & one(T)) & f_div_x)
    end
    isone(y0) && return a
    f = y0
    g = ((low ⊻ y0) >> 1) | (one(T) << (N - 1))
    delta = -t
    s0 = a
    s1 = (a >> 1) ⊻ (-T(a & one(T)) & f_div_x)
    steps = 2 * N - 2 - t
    for _ in 1:steps
        odd_g = g & one(T)
        g_mask = -odd_g
        swap = (delta > 0) & !iszero(odd_g)
        delta = ifelse(swap, 1 - delta, 1 + delta)
        f_new = ifelse(swap, g, f)
        g_xor = g ⊻ (f & g_mask)
        s0_new = ifelse(swap, s1, s0)
        s1_xor = s1 ⊻ (s0 & g_mask)
        f = f_new
        g = g_xor >> 1
        s0 = s0_new
        s1 = (s1_xor >> 1) ⊻ (-T(s1_xor & one(T)) & f_div_x)
    end
    isone(f) || throw(ArgumentError("Euclid: the modulus is not irreducible"))
    return s0
end

# Raw bit-level direct Euclid division x / y mod (x^N + low) for y ≠ 0.
@inline function euclid_div_bits(x::T, y::T, vN::Val{N}, low::T) where {T <: Union{UInt8, UInt16, UInt32}, N}
    iszero(x) && return zero(T)
    isone(y) && return x
    s0 = euclid_msb_div_unred(UInt64(x), UInt64(y), vN, UInt64(low))
    return poly_rem_bits(s0, vN, UInt64(low)) % T
end
@inline function euclid_div_bits(x::UInt64, y::UInt64, vN::Val{N}, low::UInt64) where {N}
    iszero(x) && return UInt64(0)
    isone(y) && return x
    s0 = euclid_msb_div_unred(UInt128(x), y, vN, low)
    return poly_rem_bits(s0, vN, UInt128(low)) % UInt64
end
@inline euclid_div_bits(x::UInt128, y::UInt128, vN::Val{N}, low::UInt128) where {N} =
    euclid_divsteps_bits(x, y, vN, low)

# Nimber Euclid bit helpers (polynomial bases of nimber_fast.jl exist from GF(2^16) up).
@inline nimber_euclid_bits(a::T, v::TableLevel) where {T} = nim_inv_bits(MulTable(), a, v)
@inline nimber_euclid_bits(a::T, ::Val{K}) where {T, K} =
    from_poly(euclid_inv_bits(to_poly(a), Val(1 << K), poly_modulus_bits(T)))

@inline nimber_euclid_div_bits(x::T, y::T, v::TableLevel) where {T} =
    nim_mul_bits(MulTable(), x, nim_inv_bits(MulTable(), y, v), v)
@inline function nimber_euclid_div_small(x::T, y::T, ::Val{N}) where {T <: Union{UInt16, UInt32}, N}
    xp, yp = to_poly(x), to_poly(y)
    isone(yp) && return from_poly(xp)
    s0 = euclid_msb_div_unred(UInt64(xp), UInt64(yp), Val(N), UInt64(poly_modulus_bits(T)))
    return from_poly(poly_reduce((s0 >> N) % T, s0 % T))
end
@inline nimber_euclid_div_bits(x::UInt16, y::UInt16, ::Val{4}) = nimber_euclid_div_small(x, y, Val(16))
@inline nimber_euclid_div_bits(x::UInt32, y::UInt32, ::Val{5}) = nimber_euclid_div_small(x, y, Val(32))
@inline function nimber_euclid_div_bits(x::UInt64, y::UInt64, ::Val{6})
    xp, yp = to_poly(x), to_poly(y)
    isone(yp) && return from_poly(xp)
    s0 = euclid_msb_div_unred(UInt128(xp), yp, Val(64), poly_modulus_bits(UInt64))
    return from_poly(poly_reduce((s0 >> 64) % UInt64, s0 % UInt64))
end
@inline nimber_euclid_div_bits(x::UInt128, y::UInt128, ::Val{7}) =
    from_poly(euclid_divsteps_bits(to_poly(x), to_poly(y), Val(128), poly_modulus_bits(UInt128)))

@stable default_mode = "error" begin
    # --- Strategy-dispatched inverse and divide -----------------------------------------------

    function inverse(::Fermat, a::F) where {F <: BinaryFieldElement}
        iszero(a) && throw(DivideError())
        e = multiplicative_order(F) - one(storagetype(F))
        r = one(F)
        b = a
        while !iszero(e)
            isodd(e) && (r = r * b)
            e >>= 1
            iszero(e) || (b = b * b)
        end
        return r
    end

    function inverse(::ItohTsujii, a::F) where {F <: BinaryFieldElement}
        iszero(a) && throw(DivideError())
        return itoh_tsujii(a)
    end

    function inverse(::Euclid, a::P) where {N, T, F, P <: PolyElement{N, T, F}}
        iszero(a) && throw(DivideError())
        return unsafe_frombits(P, euclid_inv_bits(bits(a), Val(N), F))
    end

    function inverse(::Euclid, a::Nimber{K, T}) where {K, T}
        iszero(a) && throw(DivideError())
        return unsafe_frombits(Nimber{K, T}, nimber_euclid_bits(bits(a), Val(K)))
    end

    # Generic strategy-dispatched division; strategies with direct division specialize below.
    @inline divide(s::Union{InvStrategy, MulStrategy}, x::F, y::F) where {F <: BinaryFieldElement} =
        x * inverse(s, y)

    # Direct LogTable division for PolyElement (N ≤ 16): a / b = g^(q + log a - log b).
    @inline function divide(::LogTable, a::P, b::P) where {N, T, F, P <: PolyElement{N, T, F}}
        lg, ex = poly_log_tables(a)
        iszero(b) && throw(DivideError())
        iszero(a) && return zero(P)
        q = (1 << N) - 1
        @inbounds idx = q + Int(lg[Int(bits(a)) + 1]) - Int(lg[Int(bits(b)) + 1]) + 1
        return unsafe_frombits(P, @inbounds ex[idx])
    end

    # Direct Euclid division for PolyElement: Euclid started at s1 = x, no separate inverse.
    # For N ≤ 64, unreduced MSB Euclid + single Barrett reduction (shift-XOR when !has_pclmul());
    # for 65 ≤ N ≤ 128, branch-free LSB divsteps in UInt128.
    @inline function divide(::Euclid, x::P, y::P) where {
            N, T <: Union{UInt8, UInt16, UInt32}, F, P <: PolyElement{N, T, F}}
        iszero(y) && throw(DivideError())
        iszero(x) && return zero(P)
        isone(y) && return x
        s0 = euclid_msb_div_unred(UInt64(bits(x)), UInt64(bits(y)), Val(N), UInt64(F))
        r = has_pclmul() ? barrett_reduce_acc(zero(P), s0) : (poly_rem_bits(s0, Val(N), UInt64(F)) % T)
        return unsafe_frombits(P, r)
    end
    @inline function divide(::Euclid, x::P, y::P) where {N, F, P <: PolyElement{N, UInt64, F}}
        iszero(y) && throw(DivideError())
        iszero(x) && return zero(P)
        isone(y) && return x
        s0 = euclid_msb_div_unred(UInt128(bits(x)), bits(y), Val(N), F)
        r = has_pclmul() ? barrett_reduce_acc(zero(P), s0) : (poly_rem_bits(s0, Val(N), UInt128(F)) % UInt64)
        return unsafe_frombits(P, r)
    end
    @inline function divide(::Euclid, x::P, y::P) where {N, F, P <: PolyElement{N, UInt128, F}}
        iszero(y) && throw(DivideError())
        return unsafe_frombits(P, euclid_divsteps_bits(bits(x), bits(y), Val(N), F))
    end

    # Direct Euclid division for nimbers: MulTable up to GF(256), polynomial basis from GF(2^16).
    function divide(::Euclid, x::Nimber{K, T}, y::Nimber{K, T}) where {K, T}
        iszero(y) && throw(DivideError())
        iszero(x) && return zero(Nimber{K, T})
        return unsafe_frombits(Nimber{K, T}, nimber_euclid_div_bits(bits(x), bits(y), Val(K)))
    end
end

@doc """
    divide(s, x::F, y::F) -> F

Compute ``x / y`` using strategy `s` (`InvStrategy` or `MulStrategy`). Defaults to
`x * inverse(s, y)`; [`LogTable`](@ref) (on `PolyElement`, ``n \\le 16``) and [`Euclid`](@ref)
compute ``x / y`` directly without a separate inverse. Throws `DivideError` when `iszero(y)`.
""" divide

poly_modulus_bits(::Type{T}) where {T <: Unsigned} =
    foldl((acc, e) -> acc | (one(T) << e), poly_modulus(T); init = zero(T))

# --- Itoh–Tsujii ------------------------------------------------------------------------------

# Byte tables of the Frobenius power x ↦ x^(2^k) on F (images of the basis vectors by k squarings).
function frobenius_table(::Type{F}, k::Int) where {F <: BinaryFieldElement}
    T = storagetype(F)
    img = zeros(T, 8 * sizeof(T))
    for i in 0:(degree(F) - 1)
        y = unsafe_frombits(F, one(T) << i)
        for _ in 1:k
            y = y * y
        end
        img[i + 1] = bits(y)
    end
    return byte_tables(img)
end

# The chain for n: a list of steps (k, times_a): β ← β^(2^k) · (times_a ? a : β), with the table
# of x ↦ x^(2^k) for each step, ending with a squaring.
function itoh_tsujii_plan(::Type{F}) where {F <: BinaryFieldElement}
    n = degree(F)
    e = n - 1
    steps = Tuple{Matrix{storagetype(F)}, Bool}[]
    tables = Dict{Int, Matrix{storagetype(F)}}()
    tab(k) = get!(() -> frobenius_table(F, k), tables, k)
    k = 1                                          # β = a = a^(2^1 - 1)
    for i in (8 * sizeof(Int) - leading_zeros(e) - 2):-1:0
        push!(steps, (tab(k), false))              # β_{2k} = β_k^(2^k) β_k
        k *= 2
        if isodd(e >> i)
            push!(steps, (tab(1), true))           # β_{k+1} = β_k^2 a
            k += 1
        end
    end
    return steps, tab(1)
end

# Unrolled at compile time, with the tables as constants of the generated code.
@generated function itoh_tsujii(a::F) where {F <: BinaryFieldElement}
    degree(F) == 1 && return :(a)                  # GF(2): a = 1
    steps, sq = itoh_tsujii_plan(F)
    body = Expr(:block, :(β = a))
    for (t, times_a) in steps
        other = times_a ? :a : :β
        push!(body.args, :(β = unsafe_frombits($F, apply_bytes($t, bits(β))) * $other))
    end
    push!(body.args, :(return unsafe_frombits($F, apply_bytes($sq, bits(β)))))
    return body
end

# --- Defaults for scalar inv and / ------------------------------------------------------------

# Polynomial bases: MulTable up to degree 8, LogTable 9..16 (polyfield.md, "Table strategies"),
# above that Euclid (branch-free MSB + UInt128 phase split beats ItohTsujii on 11/12 measured
# degrees by 1.16–2.09×, ties within 3% at 64 while beating latency, and uses zero table memory;
# inversion.md). Nimbers keep their norm-recursion defaults (nimber.jl, nimber_fast.jl).
default_inv_strategy(::Type{<:PolyElement{N}}) where {N} =
    N <= POLY_MULTABLE_MAX_DEGREE ? MulTable() : N <= POLY_LOGTABLE_MAX_DEGREE ? LogTable() :
    Euclid()

@stable default_mode = "error" begin
    Base.inv(a::PolyElement) = inverse(default_inv_strategy(typeof(a)), a)

    # Direct division where it beats x * inv(y): LogTable for 9 ≤ N ≤ 16 (1.8× faster at 16),
    # unreduced MSB Euclid for 17 ≤ N ≤ 32 (single UInt64 register for s, ~9% faster); above 32,
    # single-width Euclid + CLMul product beats both wider/reduced Euclid and Itoh–Tsujii.
    @inline function Base.:/(a::P, b::P) where {N, T, F, P <: PolyElement{N, T, F}}
        if N <= POLY_MULTABLE_MAX_DEGREE
            return mul(MulTable(), a, inverse(MulTable(), b))
        elseif N <= POLY_LOGTABLE_MAX_DEGREE
            return divide(LogTable(), a, b)
        elseif N <= 32
            return divide(Euclid(), a, b)
        else
            return a * inv(b)
        end
    end
end

# --- Bulk inversion: Montgomery's trick (J3) --------------------------------------------------

"""
    BulkInvStrategy

How [`batch_inv!`](@ref) (and [`batch_inv`](@ref), `inv.(a)`) inverts an array of elements of a
binary field:

- [`ScalarInv`](@ref): element-wise `inv` (default for table-inverted fields and nimbers up to
  `GF2_32`);
- [`MontgomeryInv`](@ref): Montgomery's simultaneous inversion trick (``3(k - 1)`` products and
  one inverse per block, 4-lane interleaved in cache-sized blocks; in the polynomial basis for
  `GF2_64`, `GF2_128` and `Nim`).

Chosen per field by [`default_bulkinv_strategy`](@ref); measurements in `src/inversion.md`.
"""
abstract type BulkInvStrategy end

"""
    ScalarInv()

Invert an array element by element with `inv`. Fastest when `inv` is a table lookup (`MulTable`,
`LogTable`, `LogTable16`) or cheaper than three multiplications (nimbers up to `GF2_32`).
"""
struct ScalarInv <: BulkInvStrategy end

"""
    MontgomeryInv(threshold::Int = 2)
    MontgomeryInv(F) = MontgomeryInv(bulkinv_threshold(F))

Invert an array of ``k`` nonzero elements by Montgomery's trick: compute prefix products
``p_i = a_1 \\cdots a_i``, invert ``p_k`` once, and recover ``a_i^{-1} = p_{i-1} \\cdot
(a_1 \\cdots a_i)^{-1}`` in a backward sweep (``3(k - 1)`` products and one inverse). Uses
four interleaved lanes in blocks of 256 elements to hide multiplication latency and stay in L1
cache; below `threshold` elements, falls back to element-wise `inv`. For `GF2_64`, `GF2_128`
(with `PCLMULQDQ`) and `Nim`, converts once per element and runs the products in the polynomial
basis.
"""
struct MontgomeryInv <: BulkInvStrategy
    threshold::Int
    function MontgomeryInv(threshold::Integer = 2)
        threshold >= 1 || throw(ArgumentError("MontgomeryInv: threshold must be ≥ 1, got $threshold"))
        return new(Int(threshold))
    end
end
MontgomeryInv(::Type{F}) where {F <: BinaryFieldElement} = MontgomeryInv(bulkinv_threshold(F))

const MONT_BLOCK = 256

bulkinv_threshold(::Type{<:BinaryFieldElement}) = 2
bulkinv_threshold(::Type{<:Union{GF2_64, GF2_128}}) = 4

"""
    default_bulkinv_strategy(F)

The [`BulkInvStrategy`](@ref) behind [`batch_inv`](@ref), [`batch_inv!`](@ref) and `inv.(a)`:
[`ScalarInv`](@ref) for nimbers up to `GF2_32` and for `PolyElement`/`Nim` of degree
``\\le 16``; [`MontgomeryInv`](@ref)`(F)` for `GF2_64`, `GF2_128`, and `PolyElement`/`Nim` of
degree ``\\ge 17``.
"""
default_bulkinv_strategy(::Type{<:BinaryFieldElement}) = ScalarInv()
default_bulkinv_strategy(::Type{<:Nimber}) = ScalarInv()
default_bulkinv_strategy(::Type{F}) where {F <: Union{GF2_64, GF2_128}} = MontgomeryInv(F)
default_bulkinv_strategy(::Type{P}) where {N, T, F, P <: PolyElement{N, T, F}} =
    N <= POLY_LOGTABLE_MAX_DEGREE ? ScalarInv() : MontgomeryInv(P)

# Core 4-lane blocked Montgomery kernel on 1-based linear-indexed non-aliasing arrays.
# Writes prefix products into `dst` (zero temporary allocations).
function mont_generic_outofplace!(dst::AbstractArray{F}, src::AbstractArray{F}) where {F <: BinaryFieldElement}
    n = length(src)
    i0 = 1
    while i0 <= n
        i1 = min(i0 + MONT_BLOCK - 1, n)
        len = i1 - i0 + 1
        if len < 8
            @inbounds dst[i0] = src[i0]
            @inbounds for i in (i0 + 1):i1
                dst[i] = dst[i - 1] * src[i]
            end
            u = inv(@inbounds dst[i1])
            @inbounds for i in i1:-1:(i0 + 1)
                dst[i] = dst[i - 1] * u
                u = u * src[i]
            end
            @inbounds dst[i0] = u
        else
            @inbounds begin
                p0 = src[i0];     dst[i0]     = p0
                p1 = src[i0 + 1]; dst[i0 + 1] = p1
                p2 = src[i0 + 2]; dst[i0 + 2] = p2
                p3 = src[i0 + 3]; dst[i0 + 3] = p3
            end
            end4 = i0 + 4 * (len >> 2) - 1
            @inbounds for j in (i0 + 4):4:end4
                p0 = p0 * src[j];     dst[j]     = p0
                p1 = p1 * src[j + 1]; dst[j + 1] = p1
                p2 = p2 * src[j + 2]; dst[j + 2] = p2
                p3 = p3 * src[j + 3]; dst[j + 3] = p3
            end
            @inbounds for j in (end4 + 1):i1
                p0 = p0 * src[j]
                dst[j] = p0
            end
            p01 = p0 * p1
            p23 = p2 * p3
            u_all = inv(p01 * p23)
            u01 = u_all * p23
            u23 = u_all * p01
            u0 = u01 * p1
            u1 = u01 * p0
            u2 = u23 * p3
            u3 = u23 * p2
            @inbounds for j in i1:-1:(end4 + 1)
                prev = j == end4 + 1 ? dst[end4 - 3] : dst[j - 1]
                dst[j] = prev * u0
                u0 = u0 * src[j]
            end
            @inbounds for j in end4:-4:(i0 + 4)
                dst[j - 3] = dst[j - 7] * u0; u0 = u0 * src[j - 3]
                dst[j - 2] = dst[j - 6] * u1; u1 = u1 * src[j - 2]
                dst[j - 1] = dst[j - 5] * u2; u2 = u2 * src[j - 1]
                dst[j]     = dst[j - 4] * u3; u3 = u3 * src[j]
            end
            @inbounds begin
                dst[i0]     = u0
                dst[i0 + 1] = u1
                dst[i0 + 2] = u2
                dst[i0 + 3] = u3
            end
        end
        i0 = i1 + 1
    end
    return dst
end

# In-place 4-lane blocked Montgomery (dst === src): copies each block's inputs into a small L1
# buffer of at most MONT_BLOCK elements so prefix products can live directly in `a`.
function mont_generic_inplace!(a::AbstractArray{F}) where {F <: BinaryFieldElement}
    n = length(a)
    buf = Vector{F}(undef, min(n, MONT_BLOCK))
    i0 = 1
    while i0 <= n
        i1 = min(i0 + MONT_BLOCK - 1, n)
        len = i1 - i0 + 1
        @inbounds for k in 1:len
            buf[k] = a[i0 + k - 1]
        end
        if len < 8
            @inbounds a[i0] = buf[1]
            @inbounds for k in 2:len
                a[i0 + k - 1] = a[i0 + k - 2] * buf[k]
            end
            u = inv(@inbounds a[i1])
            @inbounds for k in len:-1:2
                a[i0 + k - 1] = a[i0 + k - 2] * u
                u = u * buf[k]
            end
            @inbounds a[i0] = u
        else
            @inbounds begin
                p0 = buf[1]; a[i0]     = p0
                p1 = buf[2]; a[i0 + 1] = p1
                p2 = buf[3]; a[i0 + 2] = p2
                p3 = buf[4]; a[i0 + 3] = p3
            end
            end4 = 4 * (len >> 2)
            @inbounds for k in 5:4:end4
                p0 = p0 * buf[k];     a[i0 + k - 1] = p0
                p1 = p1 * buf[k + 1]; a[i0 + k]     = p1
                p2 = p2 * buf[k + 2]; a[i0 + k + 1] = p2
                p3 = p3 * buf[k + 3]; a[i0 + k + 2] = p3
            end
            @inbounds for k in (end4 + 1):len
                p0 = p0 * buf[k]
                a[i0 + k - 1] = p0
            end
            p01 = p0 * p1
            p23 = p2 * p3
            u_all = inv(p01 * p23)
            u01 = u_all * p23
            u23 = u_all * p01
            u0 = u01 * p1
            u1 = u01 * p0
            u2 = u23 * p3
            u3 = u23 * p2
            @inbounds for k in len:-1:(end4 + 1)
                prev = a[i0 + (k == end4 + 1 ? end4 - 4 : k - 2)]
                a[i0 + k - 1] = prev * u0
                u0 = u0 * buf[k]
            end
            @inbounds for k in end4:-4:5
                a[i0 + k - 4] = a[i0 + k - 8] * u0; u0 = u0 * buf[k - 3]
                a[i0 + k - 3] = a[i0 + k - 7] * u1; u1 = u1 * buf[k - 2]
                a[i0 + k - 2] = a[i0 + k - 6] * u2; u2 = u2 * buf[k - 1]
                a[i0 + k - 1] = a[i0 + k - 5] * u3; u3 = u3 * buf[k]
            end
            @inbounds begin
                a[i0]     = u0
                a[i0 + 1] = u1
                a[i0 + 2] = u2
                a[i0 + 3] = u3
            end
        end
        i0 = i1 + 1
    end
    return a
end

# Polynomial-basis 4-lane Montgomery for GF2_64 and GF2_128 nimbers (works for both dst === src
# and dst !== src because each block converts src into `buf` before writing `dst`): converts each
# element once via to_poly/from_poly and runs 3*(k-1) cheap carry-less polynomial products.
function mont_nimber_poly_linear!(dst::AbstractArray{Nimber{K, T}},
                                  src::AbstractArray{Nimber{K, T}}) where {K, T}
    n = length(src)
    buf = Vector{T}(undef, min(n, MONT_BLOCK))
    i0 = 1
    while i0 <= n
        i1 = min(i0 + MONT_BLOCK - 1, n)
        len = i1 - i0 + 1
        @inbounds for k in 1:len
            buf[k] = to_poly(bits(src[i0 + k - 1]))
        end
        if len < 8
            @inbounds p = buf[1]
            @inbounds dst[i0] = unsafe_frombits(Nimber{K, T}, p)
            @inbounds for k in 2:len
                p = poly_mulmod(p, buf[k])
                dst[i0 + k - 1] = unsafe_frombits(Nimber{K, T}, p)
            end
            u = to_poly(bits(inv(unsafe_frombits(Nimber{K, T}, from_poly(p)))))
            @inbounds for k in len:-1:2
                prev = bits(dst[i0 + k - 2])
                dst[i0 + k - 1] = unsafe_frombits(Nimber{K, T}, from_poly(poly_mulmod(prev, u)))
                u = poly_mulmod(u, buf[k])
            end
            @inbounds dst[i0] = unsafe_frombits(Nimber{K, T}, from_poly(u))
        else
            @inbounds begin
                p0 = buf[1]; dst[i0]     = unsafe_frombits(Nimber{K, T}, p0)
                p1 = buf[2]; dst[i0 + 1] = unsafe_frombits(Nimber{K, T}, p1)
                p2 = buf[3]; dst[i0 + 2] = unsafe_frombits(Nimber{K, T}, p2)
                p3 = buf[4]; dst[i0 + 3] = unsafe_frombits(Nimber{K, T}, p3)
            end
            end4 = 4 * (len >> 2)
            @inbounds for k in 5:4:end4
                p0 = poly_mulmod(p0, buf[k]);     dst[i0 + k - 1] = unsafe_frombits(Nimber{K, T}, p0)
                p1 = poly_mulmod(p1, buf[k + 1]); dst[i0 + k]     = unsafe_frombits(Nimber{K, T}, p1)
                p2 = poly_mulmod(p2, buf[k + 2]); dst[i0 + k + 1] = unsafe_frombits(Nimber{K, T}, p2)
                p3 = poly_mulmod(p3, buf[k + 3]); dst[i0 + k + 2] = unsafe_frombits(Nimber{K, T}, p3)
            end
            @inbounds for k in (end4 + 1):len
                p0 = poly_mulmod(p0, buf[k])
                dst[i0 + k - 1] = unsafe_frombits(Nimber{K, T}, p0)
            end
            p01 = poly_mulmod(p0, p1)
            p23 = poly_mulmod(p2, p3)
            u_all = to_poly(bits(inv(unsafe_frombits(Nimber{K, T}, from_poly(poly_mulmod(p01, p23))))))
            u01 = poly_mulmod(u_all, p23)
            u23 = poly_mulmod(u_all, p01)
            u0 = poly_mulmod(u01, p1)
            u1 = poly_mulmod(u01, p0)
            u2 = poly_mulmod(u23, p3)
            u3 = poly_mulmod(u23, p2)
            @inbounds for k in len:-1:(end4 + 1)
                prev = bits(dst[i0 + (k == end4 + 1 ? end4 - 4 : k - 2)])
                dst[i0 + k - 1] = unsafe_frombits(Nimber{K, T}, from_poly(poly_mulmod(prev, u0)))
                u0 = poly_mulmod(u0, buf[k])
            end
            @inbounds for k in end4:-4:5
                dst[i0 + k - 4] = unsafe_frombits(Nimber{K, T}, from_poly(poly_mulmod(bits(dst[i0 + k - 8]), u0)))
                u0 = poly_mulmod(u0, buf[k - 3])
                dst[i0 + k - 3] = unsafe_frombits(Nimber{K, T}, from_poly(poly_mulmod(bits(dst[i0 + k - 7]), u1)))
                u1 = poly_mulmod(u1, buf[k - 2])
                dst[i0 + k - 2] = unsafe_frombits(Nimber{K, T}, from_poly(poly_mulmod(bits(dst[i0 + k - 6]), u2)))
                u2 = poly_mulmod(u2, buf[k - 1])
                dst[i0 + k - 1] = unsafe_frombits(Nimber{K, T}, from_poly(poly_mulmod(bits(dst[i0 + k - 5]), u3)))
                u3 = poly_mulmod(u3, buf[k])
            end
            @inbounds begin
                dst[i0]     = unsafe_frombits(Nimber{K, T}, from_poly(u0))
                dst[i0 + 1] = unsafe_frombits(Nimber{K, T}, from_poly(u1))
                dst[i0 + 2] = unsafe_frombits(Nimber{K, T}, from_poly(u2))
                dst[i0 + 3] = unsafe_frombits(Nimber{K, T}, from_poly(u3))
            end
        end
        i0 = i1 + 1
    end
    return dst
end

# Dispatch hooks for the linear 1-based Montgomery kernel (Nim specializes these in nimfield.jl).
mont_linear_outofplace!(dst::AbstractArray{F}, src::AbstractArray{F}) where {F <: BinaryFieldElement} =
    mont_generic_outofplace!(dst, src)
mont_linear_inplace!(a::AbstractArray{F}) where {F <: BinaryFieldElement} =
    mont_generic_inplace!(a)

function mont_linear_outofplace!(dst::AbstractArray{F}, src::AbstractArray{F}) where {
        F <: Union{GF2_64, GF2_128}}
    return has_pclmul() ? mont_nimber_poly_linear!(dst, src) : mont_generic_outofplace!(dst, src)
end
function mont_linear_inplace!(a::AbstractArray{F}) where {F <: Union{GF2_64, GF2_128}}
    return has_pclmul() ? mont_nimber_poly_linear!(a, a) : mont_generic_inplace!(a)
end

# Non-linear / non-1-based arrays (Transpose, strided views, OffsetArrays): gather chunks of
# MONT_BLOCK into contiguous buffers, run the linear kernel, scatter back.
function mont_chunked!(dst::AbstractArray{F}, src::AbstractArray{F}) where {F <: BinaryFieldElement}
    n = length(src)
    b = min(n, MONT_BLOCK)
    buf_in = Vector{F}(undef, b)
    buf_out = Vector{F}(undef, b)
    inds = eachindex(dst, src)
    st = iterate(inds)
    while st !== nothing
        # Collect up to b indices (and their values) before writing back (safe even if dst === src)
        cnt = 0
        chunk_start = st
        while st !== nothing && cnt < b
            idx, state = st
            cnt += 1
            @inbounds buf_in[cnt] = src[idx]
            st = iterate(inds, state)
        end
        if cnt == b
            mont_linear_outofplace!(buf_out, buf_in)
        else
            mont_linear_outofplace!(view(buf_out, 1:cnt), view(buf_in, 1:cnt))
        end
        # Replay the same cnt indices to write buf_out into dst
        wst = chunk_start
        for k in 1:cnt
            idx, state = wst
            @inbounds dst[idx] = buf_out[k]
            wst = iterate(inds, state)
        end
    end
    return dst
end

function batch_inv_scalar!(dst::AbstractArray{F}, src::AbstractArray{F}) where {F <: BinaryFieldElement}
    @inbounds for i in eachindex(dst, src)
        dst[i] = inv(src[i])
    end
    return dst
end

# Whether an array's indices are guaranteed to map to distinct storage locations (so an in-place
# dst === src pass cannot overwrite an earlier element aliased by a later index, unlike e.g.
# view(a, [1, 2, 1])). Compile-time folded to a constant.
@inline unique_indices(::Type{<:Array}) = true
@inline unique_indices(::Type{<:SubArray{<:Any, <:Any, P, I}}) where {
        P, I <: Tuple{Vararg{Union{Base.Slice, AbstractRange, Integer}}}} = unique_indices(P)
@inline unique_indices(::Type{<:Base.ReshapedArray{<:Any, <:Any, P}}) where {P} = unique_indices(P)
@inline unique_indices(::Type{<:LinearAlgebra.Transpose{<:Any, P}}) where {P} = unique_indices(P)
@inline unique_indices(::Type{<:LinearAlgebra.Adjoint{<:Any, P}}) where {P} = unique_indices(P)
@inline unique_indices(::Type{<:AbstractArray}) = false

@inline needs_alias_copy(dst::AbstractArray, src::AbstractArray) =
    length(src) > 1 && (dst === src ? !unique_indices(typeof(dst)) : Base.mightalias(dst, src))

"""
    batch_inv!(dst, src) -> dst
    batch_inv!(a) -> a
    batch_inv!(strategy::BulkInvStrategy, dst, src) -> dst
    batch_inv!(strategy::BulkInvStrategy, a) -> a

Invert every element of `src` into `dst` (or in place in `a`), using
[`default_bulkinv_strategy`](@ref)`(eltype(src))` unless `strategy` is given. Throws
`DimensionMismatch` if `axes(dst) != axes(src)` and `DivideError` if any element is zero.
Aliasing (`dst === src`, overlapping views, or views with repeated indices) is handled safely.
"""
function batch_inv!(::ScalarInv, dst::AbstractArray{F}, src::AbstractArray{F}) where {F <: BinaryFieldElement}
    axes(dst) == axes(src) || throw(DimensionMismatch("batch_inv!: dst has axes $(axes(dst)), src has $(axes(src))"))
    needs_alias_copy(dst, src) && return batch_inv_scalar!(dst, copy(src))
    return batch_inv_scalar!(dst, src)
end

function batch_inv!(s::MontgomeryInv, dst::AbstractArray{F}, src::AbstractArray{F}) where {F <: BinaryFieldElement}
    axes(dst) == axes(src) || throw(DimensionMismatch("batch_inv!: dst has axes $(axes(dst)), src has $(axes(src))"))
    n = length(src)
    n == 0 && return dst
    if needs_alias_copy(dst, src)
        return batch_inv!(s, dst, copy(src))
    end
    if !isconcretetype(F) || n < s.threshold || n == 1
        return batch_inv_scalar!(dst, src)
    end
    if IndexStyle(dst) === IndexLinear() && IndexStyle(src) === IndexLinear() &&
       firstindex(dst) == 1 && firstindex(src) == 1
        return dst === src ? mont_linear_inplace!(dst) : mont_linear_outofplace!(dst, src)
    end
    return mont_chunked!(dst, src)
end

batch_inv!(dst::AbstractArray{F}, src::AbstractArray{F}) where {F <: BinaryFieldElement} =
    batch_inv!(default_bulkinv_strategy(F), dst, src)
batch_inv!(a::AbstractArray{F}) where {F <: BinaryFieldElement} =
    batch_inv!(default_bulkinv_strategy(F), a, a)
batch_inv!(s::BulkInvStrategy, a::AbstractArray{F}) where {F <: BinaryFieldElement} =
    batch_inv!(s, a, a)

"""
    batch_inv(src)
    batch_inv(strategy::BulkInvStrategy, src)

Out-of-place bulk inversion: returns an array of the inverses of `src`, using Montgomery's
trick where [`default_bulkinv_strategy`](@ref)`(eltype(src))` selects it (typically 3–15× faster
than element-wise `inv` for `GF2_64`, `GF2_128`, and degree ``\\ge 17`` polynomial/rank fields).
"""
batch_inv(src::AbstractArray{F}) where {F <: BinaryFieldElement} = batch_inv!(similar(src), src)
batch_inv(s::BulkInvStrategy, src::AbstractArray{F}) where {F <: BinaryFieldElement} =
    batch_inv!(s, similar(src), src)

# --- Broadcast hook for standalone inv.(a) and dst .= inv.(a) ---------------------------------
#
# Activates only for fields whose default_bulkinv_strategy is MontgomeryInv (compile-time folded;
# ScalarInv fields return Base's plain broadcast with zero overhead). Standalone `inv.(a)` and
# `dst .= inv.(a)` dispatch to `batch_inv` / `batch_inv!`; fused expressions such as
# `out .= a .+ inv.(b)` or `out .= c .* inv.(b)` unwrap BulkInvStyle and run as normal fused loops.

struct BulkInvStyle{S <: Broadcast.BroadcastStyle} <: Broadcast.BroadcastStyle end

bulkinv_style(::Type{S}) where {S} = BulkInvStyle{S}()
Broadcast.BroadcastStyle(::BulkInvStyle{S}, o::Broadcast.BroadcastStyle) where {S} =
    bulkinv_style(typeof(Broadcast.result_style(S(), o)))
Broadcast.BroadcastStyle(o::Broadcast.BroadcastStyle, ::BulkInvStyle{S}) where {S} =
    bulkinv_style(typeof(Broadcast.result_style(o, S())))
Broadcast.BroadcastStyle(::BulkInvStyle{S}, ::BulkInvStyle{R}) where {S, R} =
    bulkinv_style(typeof(Broadcast.result_style(S(), R())))
Broadcast.BroadcastStyle(::BulkInvStyle{S}, ::Broadcast.Unknown) where {S} = BulkInvStyle{S}()
Broadcast.BroadcastStyle(::Broadcast.Unknown, ::BulkInvStyle{S}) where {S} = BulkInvStyle{S}()
# Disambiguate with ConstMulStyle: keep ConstMulStyle outermost so `c .* x .+ inv.(y)` still uses MulBy(c).
Broadcast.BroadcastStyle(::ConstMulStyle{S}, ::BulkInvStyle{R}) where {S, R} =
    constmul_style(typeof(Broadcast.result_style(S(), R())))
Broadcast.BroadcastStyle(::BulkInvStyle{R}, ::ConstMulStyle{S}) where {S, R} =
    constmul_style(typeof(Broadcast.result_style(R(), S())))

# Strip BulkInvStyle when ConstMulStyle rewrites a fused tree.
unwrap_constmul(bc::Broadcast.Broadcasted{BulkInvStyle{S}}, v::Val) where {S} =
    Broadcast.Broadcasted{S}(bc.f, unwrap_args(bc.args, v), bc.axes)

unwrap_bulkinv(x) = x
unwrap_bulkinv(bc::Broadcast.Broadcasted{BulkInvStyle{S}}) where {S} =
    Broadcast.Broadcasted{S}(bc.f, map(unwrap_bulkinv, bc.args), bc.axes)

@inline bulkinv_broadcasted(::ScalarInv, a::AbstractArray) =
    unique_indices(typeof(a)) ? Broadcast.broadcasted(Broadcast.combine_styles(a), inv, a) :
        Broadcast.Broadcasted{BulkInvStyle{typeof(Broadcast.combine_styles(a))}}(inv, (a,))
@inline bulkinv_broadcasted(::MontgomeryInv, a::AbstractArray) =
    Broadcast.Broadcasted{BulkInvStyle{typeof(Broadcast.combine_styles(a))}}(inv, (a,))

@inline function Broadcast.broadcasted(::typeof(inv), a::AbstractArray{F}) where {F <: BinaryFieldElement}
    if !isconcretetype(F) || ndims(a) == 0
        return Broadcast.broadcasted(Broadcast.combine_styles(a), inv, a)
    end
    return bulkinv_broadcasted(default_bulkinv_strategy(F), a)
end

function Base.copy(bc::Broadcast.Broadcasted{BulkInvStyle{S}}) where {S}
    if bc.f === inv && length(bc.args) == 1
        a = bc.args[1]
        if a isa AbstractArray && ndims(a) > 0 &&
           eltype(a) <: BinaryFieldElement && isconcretetype(eltype(a))
            return batch_inv(a)
        end
    end
    return copy(Broadcast.instantiate(unwrap_bulkinv(bc)))
end

function Base.copyto!(dest::AbstractArray, bc::Broadcast.Broadcasted{BulkInvStyle{S}}) where {S}
    if bc.f === inv && length(bc.args) == 1
        a = bc.args[1]
        if a isa AbstractArray && ndims(a) > 0 &&
           eltype(a) <: BinaryFieldElement && isconcretetype(eltype(a)) &&
           eltype(dest) === eltype(a) && axes(dest) == axes(a)
            return batch_inv!(dest, a)
        end
    end
    return copyto!(dest, Broadcast.instantiate(unwrap_bulkinv(bc)))
end
