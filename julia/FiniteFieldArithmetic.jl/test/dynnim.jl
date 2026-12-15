# J11 / ADR-0006: DynNim{W}, elements of GF(2^d) ⊂ On_2 with the degree d at runtime.
# Oracle: the static types `nim_field(d)` (J10), whose data agree with R1.
using FiniteFieldArithmetic, Test, Random
using FiniteFieldArithmetic: bits, DynNim, nim_degree, is_admissible_degree, load_nim_degree!,
    reduce_degree, has_nim_degree

const FFA = FiniteFieldArithmetic
rng = Xoshiro(11)

# A static element and its DynNim{W} twin.
static(d, r) = nim_field(d)(r)
randrank(rng, d) = d == 128 ? rand(rng, UInt128) : rand(rng, UInt128) & ((UInt128(1) << d) - 1)

@testset "construction, storage, printing" begin
    @test sizeof(DynNim{2}) == 24
    @test DynNim(7, 5) isa DynNim{2}
    x = DynNim(7, 0x5)
    @test nim_degree(x) == 7
    @test FFA.rank(x) == 0x5
    @test_throws ArgumentError DynNim(7, 0x80)       # rank ≥ 2^7
    @test_throws ArgumentError DynNim(129, 1)        # wider than 128 bits for W = 2
    @test_throws ArgumentError DynNim(0, 0)
    @test sprint(show, DynNim(7, 0x5)) == "0x05 ∈ GF(2^7)"
    @test sprint(print, DynNim(8, 0xab)) == "0xab"
    @test zero(DynNim) == DynNim(1, 0) && one(DynNim) == DynNim(1, 1)
    @test iszero(DynNim(12, 0)) && isone(DynNim(12, 1))
    # conversions from and to the static types
    for d in (1, 2, 3, 8, 12, 64, 127, 128)
        r = randrank(rng, d)
        a = static(d, r)
        x = DynNim(a)
        @test nim_degree(x) == d && FFA.rank(x) == r
        @test x == a && a == x
        @test FFA.to_static(x) === a
    end
end

@testset "admissible degrees (ADR-0006)" begin
    @test all(is_admissible_degree, 1:128)
    @test is_admissible_degree(1155) && is_admissible_degree(130) && is_admissible_degree(384)
    @test !is_admissible_degree(256)                 # 2-part > 128
    @test !is_admissible_degree(131)                 # prime > 127
    @test !is_admissible_degree(2 * 131)
    @test all(d -> has_nim_degree(DynNim{2}, d), 1:128)
    @test !has_nim_degree(DynNim{3}, 130)            # above 128: only after load_nim_degree!
end

@testset "same degree: agrees with nim_field(d) for every d ≤ 128" begin
    for d in 1:128
        F = nim_field(d)
        for _ in 1:20
            r, s = randrank(rng, d), randrank(rng, d)
            a, b = F(r), F(s)
            x, y = DynNim(d, r), DynNim(d, s)
            @test x + y == DynNim(a + b)
            @test x * y == DynNim(a * b)
            iszero(s) || @test inv(y) == DynNim(inv(b))
            iszero(s) || @test x / y == DynNim(a / b)
        end
        @test nim_degree(DynNim(d, randrank(rng, d)) * DynNim(d, 1)) == d
    end
end

@testset "mixed degrees: lcm, agrees with promotion of the static types" begin
    pairs = [(3, 5), (2, 3), (4, 6), (6, 10), (7, 9), (8, 12), (12, 18), (5, 25), (16, 24),
             (3, 7), (11, 2), (9, 6), (42, 63), (64, 2), (127, 1), (15, 21)]
    for (m, n) in pairs
        L = lcm(m, n)
        for _ in 1:30
            a, b = static(m, randrank(rng, m)), static(n, randrank(rng, n))
            x, y = DynNim(a), DynNim(b)
            p, s = x * y, x + y
            @test nim_degree(p) == L && nim_degree(s) == L
            @test p == a * b && s == a + b              # static promotion to GF(2^L)
            @test DynNim(promote(a, b)[1]) == x
        end
    end
end

@testset "lcm above 128 without data throws" begin
    x, y = DynNim(15, 3), DynNim(77, 5)              # lcm = 1155
    @test_throws ArgumentError x * y                 # W = 2 cannot hold 1155 bits
    x3, y3 = DynNim{3}(10, 3), DynNim{3}(13, 5)       # lcm = 130, admissible, not loaded
    @test_throws ArgumentError x3 * y3
    @test_throws ArgumentError DynNim{2}(131 - 4, 1) * DynNim{2}(2, 1) * DynNim{2}(3, 1)
end

@testset "equality and hash across degrees (the same ordinal)" begin
    for d in (6, 12, 24, 30, 60, 120)
        F = nim_field(d)
        for _ in 1:20
            a = F(randrank(rng, d))
            sub = FFA.reduce_field(a)
            x = DynNim(a)
            r = reduce_degree(x)
            @test nim_degree(r) == FFA.minimal_degree(a)
            @test r == x && x == DynNim(sub)
            @test hash(x) == hash(r) == hash(a) == hash(sub)
            @test isequal(x, a)
        end
    end
    @test DynNim(6, 1) == DynNim(1, 1) == DynNim(127, 1)
    @test DynNim(4, 2) == DynNim(2, 2)               # ω... the nimber 2 lies in GF(4)
    @test DynNim(3, 2) != DynNim(2, 2)
    @test length(Set([DynNim(6, 1), DynNim(1, 1), DynNim(12, 1)])) == 1
end

@testset "field laws and powers" begin
    for (m, n, k) in ((3, 4, 6), (5, 7, 2), (9, 12, 8))
        for _ in 1:20
            x, y, z = DynNim(m, randrank(rng, m)), DynNim(n, randrank(rng, n)), DynNim(k, randrank(rng, k))
            @test (x * y) * z == x * (y * z)
            @test x * (y + z) == x * y + x * z
            iszero(x) || @test x * inv(x) == one(DynNim)
            @test x^3 == x * x * x
            @test x - y == x + y && -x == x
        end
    end
    @test_throws DivideError inv(DynNim(5, 0))
end

@testset "wider W agrees with W = 2 below 128" begin
    for (m, n) in ((3, 5), (24, 40), (127, 1), (64, 128))
        r, s = randrank(rng, m), randrank(rng, n)
        @test FFA.rank(DynNim{4}(m, r) * DynNim{4}(n, s)) == FFA.rank(DynNim{2}(m, r) * DynNim{2}(n, s))
        @test nim_degree(DynNim{4}(m, r) * DynNim{4}(n, s)) == lcm(m, n)
    end
    @test DynNim{3}(5, 3) == DynNim{2}(5, 3)
end

# Degrees above 128, from data generated by research/dynamic_degree/rank_wide.jl (test fixtures,
# test/data/nim_*.txt; not shipped with the package).
@testset "degrees above 128 (loaded data)" begin
    datadir = joinpath(@__DIR__, "data")
    for (L, W) in ((130, 3), (135, 3))
        load_nim_degree!(DynNim{W}, joinpath(datadir, "nim_$L.txt"))
        @test has_nim_degree(DynNim{W}, L)
        for m in filter(m -> L % m == 0 && m < L, 1:L)
            m <= 128 || continue
            for _ in 1:10
                a, b = DynNim{W}(m, randrank(rng, m)), DynNim{W}(m, randrank(rng, m))
                # the inclusion GF(2^m) ⊂ GF(2^L) is a ring homomorphism
                @test FFA.embed_degree(a * b, L) == FFA.embed_degree(a, L) * FFA.embed_degree(b, L)
                @test FFA.embed_degree(a + b, L) == FFA.embed_degree(a, L) + FFA.embed_degree(b, L)
                @test reduce_degree(FFA.embed_degree(a, L)) == reduce_degree(a)
            end
        end
        # GF(2) and, for even L, GF(4) are initial segments of On_2: ranks 0 … 3 are themselves
        @test FFA.rank(FFA.embed_degree(DynNim{W}(1, 1), L)) == 1
        iseven(L) && @test FFA.rank(FFA.embed_degree(DynNim{W}(2, 3), L)) == 3
        for _ in 1:30
            x, y, z = (DynNim{W}(L, rand(rng, big(0):(big(2)^L - 1))) for _ in 1:3)
            @test (x * y) * z == x * (y * z)
            @test x * (y + z) == x * y + x * z
            iszero(x) || @test x * inv(x) == one(DynNim{W})
        end
        # a mixed product whose lcm is L
        m, n = L == 130 ? (10, 13) : (27, 5)
        x, y = DynNim{W}(m, randrank(rng, m)), DynNim{W}(n, randrank(rng, n))
        @test nim_degree(x * y) == L
        @test x * y == FFA.embed_degree(x, L) * FFA.embed_degree(y, L)
    end
end
