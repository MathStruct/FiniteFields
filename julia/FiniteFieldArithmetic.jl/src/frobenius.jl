# J13: the Frobenius x ↦ x^(2^k) for every representation, the Frobenius syndrome
# x^(2^d) + x and its Hamming weight, and the nimber high-bit distance to a level. Theory,
# measurements and the contrast with R/C: frobenius.md beside this file.

"""
    frobenius(x) -> typeof(x)
    frobenius(x, k::Integer) -> typeof(x)

The Frobenius power ``x \\mapsto x^{2^k}``, a field automorphism of ``\\mathbb{F}_{2^n}``
(`n = degree(typeof(x))`, `nim_degree(x)` for [`DynNim`](@ref)). `k` is taken modulo `n`, so a
negative `k` gives the inverse power: `frobenius(frobenius(x, k), -k) == x`. `frobenius(x)` is
`frobenius(x, 1)`, the square (computed as `x * x` or as one table map, whichever measured
faster for the representation).

Static fields apply one precomputed ``\\mathbb{F}_2``-linear byte table per set bit of
`mod(k, n)` (the tables of ``x \\mapsto x^{2^{2^j}}``); `DynNim` applies its linear squaring map
`mod(k, n)` times.

```jldoctest
julia> frobenius(GF16(2), 2) == GF16(2)^4
true

julia> frobenius(frobenius(GF2_64(0x1b), 5), -5)
0x000000000000001b
```
"""
function frobenius end

"""
    frobenius_syndrome(x, d::Integer) -> typeof(x)

``\\varphi_d(x) = x^{2^d} + x``, an ``\\mathbb{F}_2``-linear map on ``\\mathbb{F}_{2^n}`` whose
kernel is ``\\mathbb{F}_{2^{\\gcd(d, n)}}``; for ``d \\mid n`` exactly the subfield
``\\mathbb{F}_{2^d}``, so `iszero(frobenius_syndrome(x, d))` tests membership. Its image has
dimension ``n - \\gcd(d, n)``.

```jldoctest
julia> frobenius_syndrome(GF2_64(0x1b), 8)      # 0x1b lies in GF(2^8)
0x0000000000000000
```
"""
function frobenius_syndrome end

"""
    syndrome_weight(x, d::Integer) -> Int

The Hamming weight of the stored bits (the rank encoding) of
[`frobenius_syndrome`](@ref)`(x, d)`: an integer in ``[0, n]``, `0` exactly on
``\\mathbb{F}_{2^{\\gcd(d, n)}}``, constant on the cosets of that subfield and subadditive,
``w(x + y) \\le w(x) + w(y)``. A graded additive distance from `x` to the subfield, **not** a
metric on the field (`src/frobenius.md`); which weights occur depends on the representation.
"""
function syndrome_weight end

"""
    level_distance(x::Nimber, j::Integer) -> Int

The nimber high-bit length: the bit length of `x >> 2^j`, i.e. the number of bit positions of `x`
above the nimber level ``\\mathbb{F}_{2^{2^j}} = \\{x < 2^{2^j}\\}``. `0` exactly when
`minimal_level(x) <= j`; at most ``n - 2^j``; ultrametric,
`level_distance(x + y, j) <= max(level_distance(x, j), level_distance(y, j))`; constant on the
cosets of level `j`. Needs `0 <= j <= K` for `x::Nimber{K}`.

```jldoctest
julia> level_distance(GF256(0x13), 2)    # 0x13 = 0b0001_0011: bit 4 lies above GF16
1
```
"""
function level_distance end

# Byte tables of x ↦ x^(2^(2^j)), j = 0, …, ⌈log₂ n⌉ - 1, as one constant tuple per field.
@generated function frobenius_pow2_tables(::Type{F}) where {F <: BinaryFieldElement}
    n = degree(F)
    m = 8 * sizeof(Int) - leading_zeros(max(n - 1, 1))
    tabs = Tuple(frobenius_table(F, 1 << j) for j in 0:(m - 1))
    return :($tabs)
end

@stable default_mode = "error" begin
    # The square: `x * x`, except where one table map beats the multiplication
    # (bench/frobenius.jl, src/frobenius.md: GF2_32 and above, and every `Nim`).
    frobenius(x::BinaryFieldElement) = x * x
    frobenius(x::Nimber{K}) where {K} = K >= 5 ? frobenius(x, 1) : x * x
    frobenius(x::Nim) = frobenius(x, 1)

    function frobenius(x::F, k::Integer) where {F <: BinaryFieldElement}
        n = degree(F)
        n == 1 && return x
        e = Int(mod(k, n))
        tabs = frobenius_pow2_tables(F)
        b, j = bits(x), 1
        while e != 0
            isodd(e) && (b = apply_bytes(@inbounds(tabs[j]), b))
            e >>= 1
            j += 1
        end
        return unsafe_frombits(F, b)
    end

    function frobenius(x::DynNim, k::Integer)
        L = nim_degree(x)
        for _ in 1:Int(mod(k, L))
            x = frobenius(x)
        end
        return x
    end

    frobenius_syndrome(x::BinaryFieldElement, d::Integer) = frobenius(x, d) + x
    frobenius_syndrome(x::DynNim, d::Integer) = frobenius(x, d) + x

    syndrome_weight(x::BinaryFieldElement, d::Integer) = count_ones(bits(frobenius_syndrome(x, d)))
    syndrome_weight(x::DynNim, d::Integer) = sum(count_ones, frobenius_syndrome(x, d).r)

    function level_distance(x::Nimber{K, T}, j::Integer) where {K, T}
        0 <= j <= K || throw(ArgumentError("level $j is not a subfield of the nimber level $K"))
        len = 8 * sizeof(T) - leading_zeros(bits(x))          # bit length, 0 for x = 0
        return max(0, len - (1 << Int(j)))
    end
end
