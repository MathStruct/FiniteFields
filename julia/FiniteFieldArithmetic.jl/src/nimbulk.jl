# Rank is linear over GF(2). Expand the images of the basis bits by doubling.
function mulby_tables!(tab::Matrix{T}, c::P) where {N, T <: Unsigned, P <: Nim{N, T}}
    p = to_nimpoly(c)
    @inbounds for j in axes(tab, 2)
        tab[1, j] = zero(T)
        for b in 0:7
            k = 8(j - 1) + b
            img = zero(T)
            if k < N
                basis = unsafe_frombits(P, one(T) << k)::Nim
                img = bits(from_nimpoly(c, p * to_nimpoly(basis)))
            end
            step = 1 << b
            for i in 1:step
                tab[step + i, j] = tab[i, j] ⊻ img
            end
        end
    end
    return tab
end

@inline (m::MulBy{P, T})(x::P) where {N, T <: Unsigned, P <: Nim{N, T}} =
    unsafe_frombits(P, apply_bytes(m.tab, bits(x), Val(cld(N, 8))))

mulby_threshold(::Type{<:Nim}) = 512
default_constmul_strategy(::Type{P}) where {P <: Nim} = LazyMulBy(P)
Broadcast.broadcasted(::typeof(*), c::P, a::AbstractArray{P}) where {P <: Nim} =
    const_mul_broadcasted(default_constmul_strategy(P), c, a, (c, a), Val(true))
Broadcast.broadcasted(::typeof(*), a::AbstractArray{P}, c::P) where {P <: Nim} =
    const_mul_broadcasted(default_constmul_strategy(P), c, a, (a, c), Val(false))
Broadcast.broadcasted(::typeof(*), c::P, a::Broadcast.Broadcasted) where {P <: Nim} =
    const_mul_broadcasted(default_constmul_strategy(P), c, a, (c, a), Val(true))
Broadcast.broadcasted(::typeof(*), a::Broadcast.Broadcasted, c::P) where {P <: Nim} =
    const_mul_broadcasted(default_constmul_strategy(P), c, a, (a, c), Val(false))

nim_poly_type(::Type{P}) where {P <: Nim} = typeof(to_nimpoly(zero(P)))
bitsliced_threshold(::Type{P}) where {P <: Nim} = bitsliced_threshold(nim_poly_type(P))
default_matmul_strategy(::Type{P}) where {P <: Nim} = default_matmul_strategy(nim_poly_type(P))

@stable default_mode = "error" function matmul_add!(
        s::Union{TableMatMul, CLMulMatMul, BitslicedMatMul}, C::StridedVecOrMat{P},
        A::StridedMatrix{P}, B::StridedVecOrMat{P}) where {P <: Nim}
    D = similar(C, nim_poly_type(P))
    matmul!(s, D, map(to_nimpoly, A), map(to_nimpoly, B))
    @inbounds for i in eachindex(C, D)
        C[i] += from_nimpoly(zero(P), D[i])
    end
    return C
end
function LinearAlgebra.mul!(C::StridedMatrix{P}, A::StridedMatrix{P}, B::StridedMatrix{P},
                            α::Scalar{P}, β::Scalar{P}) where {P <: Nim}
    return mul_add_scaled!(C, A, B, α, β)
end
function LinearAlgebra.mul!(C::StridedVector{P}, A::StridedMatrix{P}, B::StridedVector{P},
                            α::Scalar{P}, β::Scalar{P}) where {P <: Nim}
    return mul_add_scaled!(C, A, B, α, β)
end

plane_value(x::Nim) = to_nimpoly(x)
plane_values(a::AbstractVector{<:Nim}) = map(to_nimpoly, a)
plane_element(::Type{P}, x) where {P <: Nim} =
    from_nimpoly(zero(P), unsafe_frombits(nim_poly_type(P), x)::PolyElement)

function Base.Vector{P}(v::BitslicedVector{P}) where {P <: Nim}
    a = Vector{nim_poly_type(P)}(undef, length(v))
    unpack!(a, v.planes)
    return map(x -> from_nimpoly(zero(P), x), a)
end

# Accumulate all coefficients before storing any output, so c can alias either input.
@stable default_mode = "error" function mul_elementwise!(
        c::BitslicedVector{P}, a::BitslicedVector{P}, b::BitslicedVector{P}) where {N, P <: Nim{N}}
    length(a) == length(b) == length(c) || throw(DimensionMismatch("bitsliced lengths differ"))
    masks = poly_reduce_masks(to_nimpoly(zero(P)))
    u = Vector{Word4}(undef, 2N - 1)
    @inbounds for w in 1:LANES:size(a.planes, 1)
        fill!(u, ZERO4)
        for i in 1:N
            x = load4(a.planes, w, i)
            for j in 1:N
                u[i + j - 1] = u[i + j - 1] ⊻ (x & load4(b.planes, w, j))
            end
        end
        for k in 1:(N - 1)
            mask = masks[k]
            while !iszero(mask)
                j = trailing_zeros(mask) + 1
                u[j] = u[j] ⊻ u[N + k]
                mask &= mask - one(mask)
            end
        end
        for j in 1:N
            store4!(c.planes, u[j], w, j)
        end
    end
    return c
end
