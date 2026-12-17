# J12: trace and norm, absolute and relative, for every representation.
#
# Oracle, independent of the implementation: the definitions in F,
#   Tr_{F/E}(x) = Σ_{i<k} x^(2^(d i)),   N_{F/E}(x) = Π_{i<k} x^(2^(d i)),   k = n/d,
# computed by repeated squaring with the field's own `*` (itself tested against independent
# references in nimber*.jl, conway.jl, nimfield.jl, dynnim.jl), and the result read back in E
# through the standard inclusion `embed(F, ·)` (`embed_degree` for DynNim).
# Literature: Lidl–Niederreiter, Finite Fields (2nd ed., 1997), Def. 2.22 and 2.27,
# Thm. 2.23, 2.26, 2.28, 2.29; mathlib FiniteField.algebraMap_trace_eq_sum_pow,
# FiniteField.algebraMap_norm_eq_prod_pow.

using FiniteFieldArithmetic
using FiniteFieldArithmetic: bits
using Random, Test

const NIMBER_LEVELS = (GF2, GF4, GF16, GF256, GF2_16, GF2_32, GF2_64, GF2_128)

# x ↦ x^(2^s) by s squarings
frobs(x, s) = (for _ in 1:s; x = x * x; end; x)

function naive_trace(x, d, n)
    y, s = x, x
    for _ in 2:(n ÷ d)
        y = frobs(y, d)
        s += y
    end
    return s
end

function naive_norm(x, d, n)
    y, p = x, x
    for _ in 2:(n ÷ d)
        y = frobs(y, d)
        p *= y
    end
    return p
end

# F_2-rank of a list of field elements (as bit vectors)
function gf2_rank(vs)
    rows = UInt128[]
    for v in vs
        r = UInt128(bits(v))
        for p in rows
            r = min(r, r ⊻ p)
        end
        iszero(r) || push!(rows, r)
        sort!(rows; rev = true)
    end
    return length(rows)
end

basis(F) = [FiniteFieldArithmetic.unsafe_frombits(F, one(FiniteFieldArithmetic.storagetype(F)) << i)
            for i in 0:(degree(F) - 1)]

samples(F, rng, m) = degree(F) <= 12 ? collect(elements(F)) :
    vcat([zero(F), one(F)], [rand(rng, F) for _ in 1:m])

# Every property of J12 for one pair E ⊂ F (`E` a type with a standard inclusion into `F`).
function check_pair(E, F; rng = Xoshiro(12), m = 200)
    n, d = degree(F), degree(E)
    k = n ÷ d
    xs = samples(F, rng, m)
    ys = [rand(rng, F) for _ in 1:m]
    ι(a) = embed(F, a)
    # the definitions, and the value lies in E
    for x in xs
        t, nx = field_trace(E, x), field_norm(E, x)
        @test t isa E
        @test nx isa E
        @test ι(t) == naive_trace(x, d, n)
        @test ι(nx) == naive_norm(x, d, n)
    end
    # Tr additive, N multiplicative (Lidl–Niederreiter Thm. 2.23 (i), 2.28 (ii))
    for (x, y) in zip(xs, ys)
        @test field_trace(E, x + y) == field_trace(E, x) + field_trace(E, y)
        @test field_norm(E, x * y) == field_norm(E, x) * field_norm(E, y)
    end
    # Tr(1) = k mod 2, N(1) = 1, Tr(0) = N(0) = 0
    @test field_trace(E, one(F)) == (isodd(k) ? one(E) : zero(E))
    @test field_norm(E, one(F)) == one(E)
    @test iszero(field_trace(E, zero(F)))
    @test iszero(field_norm(E, zero(F)))
    # on E: Tr(a) = k a, N(a) = a^k (Thm. 2.23 (iii), 2.28 (iii))
    for a in (degree(E) <= 8 ? collect(elements(E)) : [rand(rng, E) for _ in 1:m])
        @test field_trace(E, ι(a)) == (isodd(k) ? a : zero(E))
        @test field_norm(E, ι(a)) == a^k
    end
    # Tr is onto E: the images of a basis of F span E (rank d)
    @test gf2_rank(field_trace.(E, basis(F))) == d
    # N is onto E (mathlib FiniteField.norm_surjective): exhaustively when F is small
    if n <= 12
        @test length(unique(bits.(field_norm.(E, xs)))) == 1 << d
    end
    return nothing
end

@testset "nimber fields: every pair of levels" begin
    for (j, F) in enumerate(NIMBER_LEVELS), E in NIMBER_LEVELS[1:j]
        @testset "$E ⊂ $F" begin
            check_pair(E, F)
        end
    end
end

@testset "absolute trace and norm" begin
    rng = Xoshiro(7)
    for F in (NIMBER_LEVELS..., nim_field(3), nim_field(6), nim_field(12), nim_field(127),
              conway_field(5), conway_field(12), conway_field(64), GF256_AES, GF2_128_GHASH)
        for x in samples(F, rng, 200)
            @test field_trace(x) isa GF2
            @test field_trace(x) == field_trace(GF2, x)
            @test field_norm(x) == field_norm(GF2, x)
            @test field_trace(x) == GF2(bits(naive_trace(x, 1, degree(F))))
            # N_{F/F_2}(x) = x^(2^n - 1): 1 for x ≠ 0
            @test field_norm(x) == GF2(!iszero(x))
        end
        @test field_trace(one(F)) == GF2(isodd(degree(F)))
        @test gf2_rank(field_trace.(basis(F))) == 1
    end
end

@testset "rank-encoded fields nim_field(n)" begin
    for n in (3, 6, 10, 12, 24, 30, 36, 127), d in 1:n
        n % d == 0 || continue
        E, F = nim_field(d), nim_field(n)
        @testset "$d | $n" begin
            check_pair(E, F; m = 60)
        end
    end
end

@testset "Conway fields" begin
    for n in (4, 6, 8, 12, 15, 20, 64), d in 1:n
        n % d == 0 || continue
        @testset "$d | $n" begin
            check_pair(conway_field(d), conway_field(n); m = 60)
        end
    end
end

@testset "transitivity in a tower K ⊂ E ⊂ F (Thm. 2.26, 2.29)" begin
    rng = Xoshiro(3)
    towers = [(GF2, GF4, GF256), (GF4, GF16, GF2_64), (GF16, GF256, GF2_128), (GF2, GF2_16, GF2_32),
              (nim_field(2), nim_field(6), nim_field(12)), (nim_field(3), nim_field(6), nim_field(24)),
              (GF2, nim_field(5), nim_field(10)),
              (conway_field(2), conway_field(4), conway_field(12)),
              (conway_field(3), conway_field(6), conway_field(12))]
    for (K, E, F) in towers
        for x in samples(F, rng, 100)
            @test field_trace(K, field_trace(E, x)) == field_trace(K, x)
            @test field_norm(K, field_norm(E, x)) == field_norm(K, x)
        end
    end
end

@testset "agreement across representations through embed" begin
    rng = Xoshiro(5)
    # Conway ≅ nim_field and Conway ≅ Nimber commute with the inclusions, so with Tr and N
    for (n, d) in ((6, 2), (6, 3), (12, 4), (8, 2), (8, 4), (64, 8), (15, 5))
        C, Cd = conway_field(n), conway_field(d)
        R, Rd = nim_field(n), nim_field(d)
        for x in samples(C, rng, 100)
            y = embed(R, x)
            @test embed(Rd, field_trace(Cd, x)) == field_trace(Rd, y)
            @test embed(Rd, field_norm(Cd, x)) == field_norm(Rd, y)
            @test field_trace(x) == field_trace(y)
        end
    end
    # a nimber subfield of a rank-encoded field
    for x in samples(nim_field(12), rng, 100)
        @test embed(nim_field(12), field_norm(GF16, x)) == naive_norm(x, 4, 12)
        @test field_norm(GF16, x) == field_norm(nim_field(4), x)
    end
end

@testset "DynNim" begin
    rng = Xoshiro(11)
    for L in (1, 2, 6, 12, 24, 30, 64, 128), d in 1:L
        L % d == 0 || continue
        R, Rd = nim_field(L), nim_field(d)
        for _ in 1:(L <= 30 ? 30 : 8)
            a = rand(rng, R)
            x = DynNim(a)
            t, nx = field_trace(x, d), field_norm(x, d)
            @test t isa DynNim
            @test nim_degree(t) == d && nim_degree(nx) == d
            @test t == field_trace(Rd, a)
            @test nx == field_norm(Rd, a)
        end
        x = DynNim(rand(rng, R))
        @test field_trace(x) == field_trace(x, 1)
        @test field_norm(x) == field_norm(x, 1)
        @test field_norm(x) == DynNim(GF2(!iszero(x)))
        @test field_trace(x, L) == x
        @test field_norm(x, L) == x
    end
    @test_throws ArgumentError field_trace(DynNim(nim_field(6)(5)), 4)
    @test_throws ArgumentError field_norm(DynNim(nim_field(6)(5)), 0)
end

@testset "errors" begin
    @test_throws ArgumentError field_trace(GF16, nim_field(6)(1))               # 4 ∤ 6
    @test_throws ArgumentError field_norm(conway_field(4), conway_field(6)(3))  # 4 ∤ 6
    @test_throws ArgumentError field_trace(GF16, GF256_AES(3))                  # no standard inclusion
    @test_throws ArgumentError field_norm(GF16, GF2_128_GHASH(3))
    # a nimber subfield of a Conway field: through the standard inclusion GF16 → conway_field(8)
    x = conway_field(8)(0x53)
    @test embed(conway_field(8), field_trace(GF16, x)) == naive_trace(x, 4, 8)
    @test field_trace(GF256_AES, GF256_AES(3)) === GF256_AES(3)                 # E = F
    @test field_norm(GF256_AES, GF256_AES(3)) === GF256_AES(3)
end
