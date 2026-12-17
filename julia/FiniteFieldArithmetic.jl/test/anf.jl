# J15: the algebraic normal form (Möbius transform) of a function on F_{2^n}, read through the
# bit encoding, and the algebraic degree over F_2 of each output bit.
#
# Oracle, independent of the butterfly: the coefficient of the monomial x^u = Π_{i ∈ u} x_i is
# a_u = Σ_{x ⊆ u} f(x) (Möbius inversion on the Boolean lattice; mathlib
# IncidenceAlgebra.moebius_inversion_bot, with μ(x, u) = (-1)^{|u| - |x|} = 1 in characteristic 2),
# computed here by enumerating the subsets of u, O(3^n).

using FiniteFieldArithmetic
using FiniteFieldArithmetic: bits, storagetype, unsafe_frombits
using Random, Test

# a_u by subset enumeration: x runs over the submasks of u
function af_direct(vals::Vector{T}) where {T}
    N = length(vals)
    a = zeros(T, N)
    for u in 0:(N - 1)
        x, s = u, zero(T)
        while true
            s ⊻= vals[x + 1]
            x == 0 && break
            x = (x - 1) & u
        end
        a[u + 1] = s
    end
    return a
end

af_table(f, F) = [f(x) for x in elements(F)]
af_deg(f, F) = algebraic_degree(f, F)

# a random F_2-linear map F → F (images of the unit vectors) plus a constant
function af_affine(rng, F)
    n = degree(F)
    imgs = [rand(rng, F) for _ in 1:n]
    b = rand(rng, F)
    return x -> b + sum((isodd(bits(x) >> (i - 1)) ? imgs[i] : zero(F) for i in 1:n); init = zero(F))
end

@testset "transform: against subset sums, involution" begin
    rng = Xoshiro(15)
    for n in 0:10, T in (UInt8, UInt32, UInt128)
        v = rand(rng, T, 1 << n)
        a = anf!(copy(v))
        @test a == af_direct(v)
        @test anf!(copy(a)) == v                                   # the transform is an involution
    end
    @test_throws ArgumentError anf!(zeros(UInt8, 6))
    for F in (GF16, GF256, nim_field(6), conway_field(8), GF256_AES)
        f = x -> x * x * x + F(3) * x
        @test anf(f, F) == af_direct(bits.(af_table(f, F)))
    end
    # the output may be any field, Bool or Unsigned
    @test anf(x -> field_trace(x), GF256) == af_direct(bits.(af_table(field_trace, GF256)))
    @test anf(x -> isodd(bits(x)), GF16) == af_direct(UInt8[isodd(i) for i in 0:15])
    @test anf(x -> bits(x) % UInt16, GF16) == af_direct(UInt16.(0:15))
end

@testset "degrees: definition" begin
    # a_u for u = 0b0101 in bit 0 and u = 0b0111 in bit 2: degrees 2 and 3
    c = zeros(UInt8, 8)
    c[0b101 + 1] = 0x01
    c[0b111 + 1] = 0x04
    c[1] = 0x02                                                    # the constant 1 in bit 1
    @test algebraic_degrees(c, 3) == [2, 0, 3]
    @test algebraic_degrees(zeros(UInt8, 8), 2) == [-1, -1]          # the zero function
    @test algebraic_degree(x -> zero(x), GF16) == -1
    @test algebraic_degree(x -> one(x), GF16) == 0
    @test algebraic_degrees(x -> x, GF16) == [1, 1, 1, 1]
    @test_throws ArgumentError algebraic_degree(identity, GF2_32)   # n > 20: not a diagnostic
end

const AF_FIELDS = Any[GF2, GF4, GF16, GF256, GF2_16, nim_field(3), nim_field(5), nim_field(6),
                      nim_field(10), nim_field(12), conway_field(4), conway_field(6),
                      conway_field(8), conway_field(9), GF256_AES]

@testset "known degrees" begin
    rng = Xoshiro(1)
    for F in AF_FIELDS
        n = degree(F)
        for _ in 1:3
            @test af_deg(af_affine(rng, F), F) <= 1
        end
        a, b = rand(rng, F), rand(rng, F)
        @test af_deg(x -> (iszero(a) ? one(F) : a) * x + b, F) == 1    # field-affine, a ≠ 0
        @test af_deg(frobenius, F) == 1
        @test af_deg(x -> field_trace(x), F) == 1
        @test af_deg(x -> x * x * x, F) == (n >= 2 ? 2 : 1)
        @test af_deg(x -> iszero(x) ? x : inv(x), F) == max(n - 1, 1)   # x^(2^n - 2)
        # the power maps: deg x^e = wt(e) for 1 ≤ e ≤ 2^n - 2
        if n <= 8
            for e in 1:((1 << n) - 2)
                @test af_deg(x -> x^e, F) == count_ones(e)
            end
        end
    end
    # inversion on 20 bits, the largest allowed field
    F = nim_field(20)
    @test af_deg(x -> iszero(x) ? x : inv(x), F) == 19
end

@testset "invariance under a change of representation" begin
    # x ↦ x^3 composed with an injective F_2-linear map (embed) keeps degree 2; x^7 has degree 3 everywhere
    for (E, F) in ((GF256, conway_field(8)), (GF16, conway_field(8)), (GF16, nim_field(4)))
        @test af_deg(x -> embed(F, x)^3, E) == 2
        @test af_deg(x -> x^7, E) == af_deg(x -> x^7, F) == 3
    end
end

@testset "relative norm and the transverse gate (J12, J14)" begin
    # N_{F/E}(x) = x^((2^n - 1)/(2^d - 1)) = x^(1 + 2^d + … + 2^(d(k-1))): degree k = n/d
    for (E, F) in ((GF16, GF256), (GF4, GF256), (GF4, GF16), (GF16, GF2_16), (nim_field(4), nim_field(12)))
        k = degree(F) ÷ degree(E)
        @test af_deg(x -> field_norm(E, x), F) == k
    end
    # the transverse gate is quadratic (J14 tested this by third derivatives)
    for (F, d) in ((GF256, 4), (GF256, 2), (nim_field(6), 3), (nim_field(6), 2), (nim_field(12), 4),
                   (conway_field(12), 3))
        S = SubfieldSplitting(F, d)
        @test af_deg(x -> transverse_gate(S, x), F) == 2
        @test af_deg(x -> split_subfield(S, x)[2], F) == 1
    end
end
