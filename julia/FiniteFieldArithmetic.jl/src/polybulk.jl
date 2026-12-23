# Bulk and array operations for polynomial-basis fields (backlog J1a): multiplication by a fixed
# constant (`MulBy`, `ConstMulStrategy` in `c .* a`), and matrix products (`matmul!`, `*`, `mul!`)
# with `ScalarMatMul`, `TableMatMul`, `CLMulMatMul` (direct carry-less accumulation with one
# Barrett reduction per entry, no basis conversion), and `BitslicedMatMul` (Boothby–Bradshaw
# Karatsuba polynomial multiplication on bit matrices over GF(2) + linear reduction mod f).
# Theory, design and measurements: polybulk.md beside this file.

# --- Multiplication by a constant (MulBy) -----------------------------------------------------

@generated poly_nbytes_val(::PolyElement{N}) where {N} = :(Val($(cld(N, 8))))

# Byte tables of x ↦ c ⋅ x in GF(2)[x]/(x^N + F), written into `tab` (256 × ⌈N/8⌉).
# For N ≤ 8 this copies the row for c from the compile-time product table; above, the images
# c ⋅ x^k mod f are stepped by N shifts and conditional XORs and expanded per byte by doubling,
# allocating nothing beyond `tab`.
function mulby_tables!(tab::Matrix{T}, c::P) where {N, T <: Unsigned, F, P <: PolyElement{N, T, F}}
    if N <= POLY_MULTABLE_MAX_DEGREE
        mt, _ = poly_mul_table(c)
        off = Int(bits(c)) << N
        q = 1 << N
        @inbounds for b in 1:q
            tab[b, 1] = mt[off + b]
        end
        @inbounds for b in (q + 1):256
            tab[b, 1] = zero(T)
        end
        return tab
    end
    nbytes = cld(N, 8)
    mask = max_bits(P)
    top = one(T) << (N - 1)
    v = bits(c)
    @inbounds for j in 0:(nbytes - 1)
        tab[1, j + 1] = zero(T)
        for b in 0:7
            k = 8j + b
            if k < N
                img = v
                v = ((v << 1) & mask) ⊻ (iszero(v & top) ? zero(T) : F)
            else
                img = zero(T)
            end
            step = 1 << b
            for s in 0:(step - 1)
                tab[step + s + 1, j + 1] = tab[s + 1, j + 1] ⊻ img
            end
        end
    end
    return tab
end

@inline (m::MulBy{P, T})(x::P) where {N, T <: Unsigned, F, P <: PolyElement{N, T, F}} =
    unsafe_frombits(P, apply_bytes(m.tab, bits(x), poly_nbytes_val(x)))

# --- Constant times array in broadcasts (ConstMulStrategy) ------------------------------------

# Calibrated by bench/polybulk.jl constmul (src/polybulk.md):
# - N ≤ 8: poly_mul_table is already a flat constant Vector{UInt8} with loop-invariant c << N;
#   MulBy never beat ScalarConstMul across all three expressions (new, into, fused) at any
#   measured length (only a 0.290 vs 0.293 ns fused tick at Conway 2^8, n = 16384).
# - 9 ≤ N ≤ 96: MulBy beats LogTable (9..16) and CLMul (17..96); thresholds below are
#   interpolated across degree ranges from the measured degrees in src/polybulk.md.
# - 97 ≤ N ≤ 128 (13..16 byte columns): table lookups did not beat 8-PCLMULQDQ Barrett CLMul
#   at any measured length.
function mulby_threshold(::Type{<:PolyElement{N}}) where {N}
    N <= 8 && return 96
    N <= 13 && return 512
    N <= 16 && return 256
    N <= 32 && return 64
    N <= 48 && return 128
    N <= 56 && return 256
    N <= 64 && return 384
    N <= 80 && return 256
    return 512
end

default_constmul_strategy(::Type{P}) where {N, P <: PolyElement{N}} =
    (9 <= N <= 96) ? LazyMulBy(P) : ScalarConstMul()

Broadcast.broadcasted(::typeof(*), c::P, a::AbstractArray{P}) where {P <: PolyElement} =
    const_mul_broadcasted(default_constmul_strategy(P), c, a, (c, a), Val(true))
Broadcast.broadcasted(::typeof(*), a::AbstractArray{P}, c::P) where {P <: PolyElement} =
    const_mul_broadcasted(default_constmul_strategy(P), c, a, (a, c), Val(false))
Broadcast.broadcasted(::typeof(*), c::P, a::Broadcast.Broadcasted) where {P <: PolyElement} =
    const_mul_broadcasted(default_constmul_strategy(P), c, a, (c, a), Val(true))
Broadcast.broadcasted(::typeof(*), a::Broadcast.Broadcasted, c::P) where {P <: PolyElement} =
    const_mul_broadcasted(default_constmul_strategy(P), c, a, (a, c), Val(false))

# --- Matrix products: TableMatMul and CLMulMatMul ---------------------------------------------

# Unchecked hardware carry-less 128-bit product and low word (caller has checked `has_pclmul()`).
@stable default_mode = "error" begin
    @inline function clmul128_unchecked(a::UInt128, b::UInt128)
        a1, a0 = (a >> 64) % UInt64, a % UInt64
        b1, b0 = (b >> 64) % UInt64, b % UInt64
        l = clmul64_unchecked(a0, b0)
        h = clmul64_unchecked(a1, b1)
        m = clmul64_unchecked(a0 ⊻ a1, b0 ⊻ b1) ⊻ l ⊻ h
        return (h ⊻ (m >> 64), l ⊻ (m << 64))
    end
    @inline function clmul128_lo_unchecked(a::UInt128, b::UInt128)
        a1, a0 = (a >> 64) % UInt64, a % UInt64
        b1, b0 = (b >> 64) % UInt64, b % UInt64
        return clmul64_unchecked(a0, b0) ⊻
               ((clmul64_unchecked(a0, b1) ⊻ clmul64_unchecked(a1, b0)) << 64)
    end

    # Exact Barrett reduction modulo f = x^N + F of an unreduced sum of products (degree ≤ 2N - 2).
    @inline function barrett_reduce_acc(::P, acc::UInt64) where {
            N, T <: Union{UInt8, UInt16, UInt32}, F, P <: PolyElement{N, T, F}}
        μ = barrett_mu(P) % UInt64
        H = acc >> N
        q = H ⊻ ((clmul64_unchecked(H, μ) >> N) % UInt64)
        r = acc ⊻ (clmul64_unchecked(q, F % UInt64) % UInt64)
        return (r % T) & max_bits(P)
    end
    @inline function barrett_reduce_acc(::P, acc::UInt128) where {N, F, P <: PolyElement{N, UInt64, F}}
        μ = barrett_mu(P)
        H = (acc >> N) % UInt64
        q = H ⊻ ((clmul64_unchecked(H, μ) >> N) % UInt64)
        r = (acc % UInt64) ⊻ (clmul64_unchecked(q, F) % UInt64)
        return r & max_bits(P)
    end
    @inline function barrett_reduce_acc(::P, acc::NTuple{3, UInt128}) where {
            N, F, P <: PolyElement{N, UInt128, F}}
        l, h, m = acc
        m ⊻= l ⊻ h
        hi = h ⊻ (m >> 64)
        lo = l ⊻ (m << 64)
        μ = barrett_mu(P)
        H = (lo >> N) | (hi << (128 - N))
        th, tl = clmul128_unchecked(H, μ)
        q = H ⊻ ((tl >> N) | (th << (128 - N)))
        return (lo ⊻ clmul128_lo_unchecked(q, F)) & max_bits(P)
    end

    # Unreduced Σ_k a_k b_k in F_2[x] for carry-less matrix products (no basis conversion).
    @inline function poly_dot_acc(a::AbstractVector{T},
                                  b::AbstractVector{T}) where {T <: Union{UInt8, UInt16, UInt32}}
        acc = zero(UInt64)
        @inbounds for k in eachindex(a, b)
            acc ⊻= clmul64_unchecked(a[k] % UInt64, b[k] % UInt64) % UInt64
        end
        return acc
    end
    @inline function poly_dot_acc(a::AbstractVector{UInt64}, b::AbstractVector{UInt64})
        acc = zero(UInt128)
        @inbounds for k in eachindex(a, b)
            acc ⊻= clmul64_unchecked(a[k], b[k])
        end
        return acc
    end
    @inline function poly_dot_acc(a::AbstractVector{UInt128}, b::AbstractVector{UInt128})
        l = h = m = zero(UInt128)
        @inbounds for k in eachindex(a, b)
            x, y = a[k], b[k]
            x1, x0 = (x >> 64) % UInt64, x % UInt64
            y1, y0 = (y >> 64) % UInt64, y % UInt64
            l ⊻= clmul64_unchecked(x0, y0)
            h ⊻= clmul64_unchecked(x1, y1)
            m ⊻= clmul64_unchecked(x0 ⊻ x1, y0 ⊻ y1)
        end
        return (l, h, m)
    end

    # C += A B, TableMatMul for PolyElement.
    function matmul_add!(::TableMatMul, C::StridedVecOrMat{P}, A::StridedMatrix{P},
                         B::StridedVecOrMat{P}) where {N, T, F, P <: PolyElement{N, T, F}}
        nb = poly_nbytes_val(zero(P))
        tab = Matrix{T}(undef, 256, cld(N, 8))
        @inbounds for j in axes(B, 2), k in axes(A, 2)
            b = B[k, j]
            iszero(b) && continue
            mulby_tables!(tab, b)
            for i in axes(A, 1)
                C[i, j] += unsafe_frombits(P, apply_bytes(tab, bits(A[i, k]), nb))
            end
        end
        return C
    end

    # C += A B, CLMulMatMul for PolyElement: direct carry-less accumulation + single Barrett
    # reduction per entry of C (no basis conversion).
    function matmul_add!(::CLMulMatMul, C::StridedVecOrMat{P}, A::StridedMatrix{P},
                         B::StridedVecOrMat{P}) where {P <: PolyElement}
        has_pclmul() || return matmul_add!(ScalarMatMul(default_strategy(P)), C, A, B)
        clmul_by_columns(P, size(A, 1), size(A, 2), size(B, 2)) &&
            return clmul_columns_add!(C, A, B)
        return clmul_transposed_add!(C, A, B)
    end

    function clmul_transposed_add!(C::StridedVecOrMat{P}, A::StridedMatrix{P},
                                   B::StridedVecOrMat{P}) where {N, T, F, P <: PolyElement{N, T, F}}
        m, p = size(A)
        q = size(B, 2)
        At = Matrix{T}(undef, p, m)
        Bp = Matrix{T}(undef, p, q)
        @inbounds for i in 1:m, k in 1:p
            At[k, i] = bits(A[i, k])
        end
        @inbounds for j in 1:q, k in 1:p
            Bp[k, j] = bits(B[k, j])
        end
        z = zero(P)
        @inbounds for j in 1:q, i in 1:m
            acc = poly_dot_acc(view(At, :, i), view(Bp, :, j))
            C[i, j] += unsafe_frombits(P, barrett_reduce_acc(z, acc))
        end
        return C
    end

    function clmul_columns_add!(C::StridedVecOrMat{P}, A::StridedMatrix{P},
                                B::StridedVecOrMat{P}) where {N, T, F, P <: PolyElement{N, T, F}}
        acc = Vector{poly_acc_type(T)}(undef, size(A, 1))
        z = zero(P)
        @inbounds for j in axes(B, 2)
            fill!(acc, poly_acc_zero(T))
            for k in axes(A, 2)
                b = bits(B[k, j])
                iszero(b) && continue
                for i in axes(A, 1)
                    acc[i] = poly_mac(acc[i], bits(A[i, k]), b)
                end
            end
            for i in axes(A, 1)
                C[i, j] += unsafe_frombits(P, barrett_reduce_acc(z, acc[i]))
            end
        end
        return C
    end
end

# Without basis conversions, the column path avoids transposing and copying A, reads A in
# storage order, and beat the transposed path across all measured matvec shapes and nearly all
# square shapes (bench/polybulk.jl; src/polybulk.md).
clmul_by_columns(::Type{<:PolyElement}, m::Integer, p::Integer, q::Integer) = true

# --- Matrix products: BitslicedMatMul (Boothby–Bradshaw Karatsuba + mod f) --------------------

# Compile-time masks: masks[k] = x^(N + k - 1) mod f for k = 1 .. N - 1.
@generated function poly_reduce_masks(::P) where {N, T <: Unsigned, F, P <: PolyElement{N, T, F}}
    masks = Vector{T}(undef, N - 1)
    if N > 1
        mask = max_bits(P)
        top = one(T) << (N - 1)
        v = F
        for k in 1:(N - 1)
            masks[k] = v
            v = ((v << 1) & mask) ⊻ (iszero(v & top) ? zero(T) : F)
        end
    end
    return :($masks)
end

@stable default_mode = "error" begin
    function matmul_add!(::BitslicedMatMul, C::StridedVecOrMat{P}, A::StridedMatrix{P},
                         B::StridedVecOrMat{P}) where {N, T, F, P <: PolyElement{N, T, F}}
        m, p = size(A)
        q = size(B, 2)
        (m == 0 || p == 0 || q == 0) && return C
        vn = Val(N)
        nw = cld(p, 64)
        L = left_planes(A, vn)
        R = right_planes(B, 64 * nw, vn)
        U = Array{Word4, 3}(undef, size(R, 1), m, 2N - 1)
        Tbuf = Vector{Word4}(undef, 8 * 256)
        poly_bitsliced_matmul!(U, 0, L, 0, R, 0, N, Tbuf)
        poly_reduce_planes!(U, poly_reduce_masks(zero(P)), N)
        add_right_planes!(C, U, vn)
        return C
    end

    # U[:, :, uo + 1 : uo + 2np - 1] = polynomial product over GF(2)[x] of the np-plane matrices
    # L[:, :, lo + 1 : lo + np] and R[:, :, ro + 1 : ro + np], by Karatsuba with Four Russians
    # (`gf2_matmul_add!`) at the base case np = 1. Overwrites its slice of U completely.
    function poly_bitsliced_matmul!(U::Array{Word4, 3}, uo::Int, L::Array{UInt64, 3}, lo::Int,
                                    R::Array{Word4, 3}, ro::Int, np::Int, Tbuf::Vector{Word4})
        if np == 1
            fill!(view(U, :, :, uo + 1), ZERO4)
            gf2_matmul_add!(U, uo + 1, L, lo + 1, R, ro + 1, Tbuf)
            return U
        end
        m = np >> 1
        h = np - m                                                 # 1 ≤ m ≤ h
        nc, nrows = size(U, 1), size(U, 2)
        poly_bitsliced_matmul!(U, uo, L, lo, R, ro, m, Tbuf)                  # D (2m - 1 planes)
        fill!(view(U, :, :, uo + 2m), ZERO4)                                  # degree 2m - 1
        poly_bitsliced_matmul!(U, uo + 2m, L, lo + m, R, ro + m, h, Tbuf)     # C (2h - 1 planes)
        SL = Array{UInt64, 3}(undef, size(L, 1), size(L, 2), h)
        SR = Array{Word4, 3}(undef, size(R, 1), size(R, 2), h)
        @inbounds for j in 1:m
            for x in axes(L, 2), w in axes(L, 1)
                SL[w, x, j] = L[w, x, lo + j] ⊻ L[w, x, lo + m + j]
            end
            for x in axes(R, 2), w in axes(R, 1)
                SR[w, x, j] = R[w, x, ro + j] ⊻ R[w, x, ro + m + j]
            end
        end
        if h > m
            @inbounds for x in axes(L, 2), w in axes(L, 1)
                SL[w, x, h] = L[w, x, lo + m + h]
            end
            @inbounds for x in axes(R, 2), w in axes(R, 1)
                SR[w, x, h] = R[w, x, ro + m + h]
            end
        end
        E = Array{Word4, 3}(undef, nc, nrows, 2h - 1)
        poly_bitsliced_matmul!(E, 0, SL, 0, SR, 0, h, Tbuf)                   # E = (A0+A1)(B0+B1)
        @inbounds for j in 1:(2m - 1)
            for x in 1:nrows, w in 1:nc
                E[w, x, j] = E[w, x, j] ⊻ U[w, x, uo + j]                     # E ⊕ D
            end
        end
        @inbounds for j in 1:(2h - 1)
            for x in 1:nrows, w in 1:nc
                E[w, x, j] = E[w, x, j] ⊻ U[w, x, uo + 2m + j]                # E ⊕ D ⊕ C
            end
        end
        @inbounds for j in 1:(2h - 1)
            for x in 1:nrows, w in 1:nc
                U[w, x, uo + m + j] = U[w, x, uo + m + j] ⊻ E[w, x, j]        # + x^m (E ⊕ D ⊕ C)
            end
        end
        return U
    end

    # Reduce the high planes U[:, :, n + 1 : 2n - 1] modulo f into U[:, :, 1 : n] in place.
    function poly_reduce_planes!(U::Array{Word4, 3}, masks::Vector{T}, n::Int) where {T <: Unsigned}
        nc, nrows = size(U, 1), size(U, 2)
        @inbounds for k in 1:(n - 1)
            s = masks[k]
            while s != 0
                j = trailing_zeros(s) + 1
                s &= s - one(s)
                for x in 1:nrows, w in 1:nc
                    U[w, x, j] = U[w, x, j] ⊻ U[w, x, n + k]
                end
            end
        end
        return U
    end
end

# --- Default matrix-product strategy and LinearAlgebra.mul! for PolyElement -------------------

# Calibrated by bench/polybulk.jl matmul (src/polybulk.md): conservative defaults interpolated
# from the measured crossovers (rounding up at degree 32 and degree 128 where the margin at the
# lower grid point was under 5%). The drop at N = 65 reflects CLMul switching from one 64-bit
# carry-less product per term to three (Karatsuba).
function bitsliced_threshold(::Type{<:PolyElement{N}}) where {N}
    N <= 2 && return 32
    N <= 4 && return 48
    N <= 8 && return 96
    N <= 16 && return 128
    N <= 24 && return 192
    N <= 48 && return 256
    N <= 64 && return 384
    N <= 80 && return 192
    N <= 104 && return 256
    return 384
end

default_matmul_strategy(::Type{P}) where {P <: PolyElement} =
    BySizeMatMul(CLMulMatMul(), BitslicedMatMul(), bitsliced_threshold(P))

function LinearAlgebra.mul!(C::StridedMatrix{P}, A::StridedMatrix{P}, B::StridedMatrix{P},
                            α::Scalar{P}, β::Scalar{P}) where {P <: PolyElement}
    return mul_add_scaled!(C, A, B, α, β)
end
function LinearAlgebra.mul!(C::StridedVector{P}, A::StridedMatrix{P}, B::StridedVector{P},
                            α::Scalar{P}, β::Scalar{P}) where {P <: PolyElement}
    return mul_add_scaled!(C, A, B, α, β)
end
