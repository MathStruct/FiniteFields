# J13: the Frobenius x ↦ x^(2^k) as public API, the Frobenius syndrome x^(2^d) + x and its
# Hamming weight, and the nimber high-bit distance to a nimber level.
#
# Oracle, independent of the implementation: repeated squaring with the field's own `*` (itself
# tested against independent references in nimber*.jl, conway.jl, nimfield.jl, dynnim.jl).
# Literature: Lidl–Niederreiter, Finite Fields (2nd ed., 1997), Thm. 2.14 (the Frobenius
# generates Gal(F_{q^m}/F_q)) and Thm. 2.3 with its proof (F_{2^d} = {x : x^(2^d) = x} inside
# F_{2^n} for d | n); cited from memory, not checked against the book.
# mathlib: FiniteField.frobenius_pow, FiniteField.roots_X_pow_card_sub_X.

using FiniteFieldArithmetic
using FiniteFieldArithmetic: bits, storagetype, unsafe_frombits
using Random, Test

# x ↦ x^(2^s) by s ≥ 0 squarings
fb_sq(x, s) = (for _ in 1:s; x = x * x; end; x)

# the smallest d ≥ 1 with x^(2^d) = x
function fb_degree(x)
    y, d = x * x, 1
    while y != x
        y, d = y * y, d + 1
    end
    return d
end

fb_samples(F, rng, m) = degree(F) <= 12 ? collect(elements(F)) :
    vcat([zero(F), one(F)], [rand(rng, F) for _ in 1:m])

fb_basis(F) = [unsafe_frombits(F, one(storagetype(F)) << i) for i in 0:(degree(F) - 1)]

# F_2-rank of a list of bit patterns
function fb_rank(vs)
    rows = UInt128[]
    for v in vs
        r = UInt128(v)
        for p in rows
            r = min(r, r ⊻ p)
        end
        iszero(r) || push!(rows, r)
        sort!(rows; rev = true)
    end
    return length(rows)
end

# Every property of J13 for one static field type F.
function check_frobenius(F; rng = Xoshiro(13), m = 100)
    n = degree(F)
    xs = fb_samples(F, rng, m)
    ks = unique(vcat(0:min(n, 9), [n - 1, n, n + 1, 2n + 3, -1, -n, -n - 2]))
    for x in xs
        @test frobenius(x) === x * x
        for k in ks
            y = frobenius(x, k)
            @test y isa F
            @test y == fb_sq(x, mod(k, n))
            @test frobenius(y, -k) == x                              # σ^(-k) σ^k = id
        end
        @test frobenius(x, big(n) + 1) == x * x                      # any Integer
    end
    # an automorphism: additive, multiplicative
    for _ in 1:20
        x, y = rand(rng, F), rand(rng, F)
        k = rand(rng, 0:(n - 1))
        @test frobenius(x + y, k) == frobenius(x, k) + frobenius(y, k)
        @test frobenius(x * y, k) == frobenius(x, k) * frobenius(y, k)
    end
    # syndrome and its weight, for every d (d ∤ n included: kernel F_{2^gcd(d,n)})
    for d in unique(vcat(0:min(n, 13), [n, n + 1, -1]))
        g = gcd(d, n)
        for x in xs
            s = frobenius_syndrome(x, d)
            @test s isa F
            @test s == fb_sq(x, mod(d, n)) + x
            @test iszero(s) == (g % fb_degree(x) == 0)               # ker = F_{2^gcd(d,n)}
            w = syndrome_weight(x, d)
            @test w isa Int
            @test w == count_ones(bits(s))
            @test 0 <= w <= n
            @test (w == 0) == iszero(s)
        end
        for _ in 1:20
            x, y = rand(rng, F), rand(rng, F)
            @test frobenius_syndrome(x + y, d) == frobenius_syndrome(x, d) + frobenius_syndrome(y, d)
            @test syndrome_weight(x + y, d) <= syndrome_weight(x, d) + syndrome_weight(y, d)
        end
        # the image has dimension n - gcd(d, n)
        @test fb_rank([bits(frobenius_syndrome(b, d)) for b in fb_basis(F)]) == n - g
    end
    return nothing
end

@testset "nimber levels" begin
    for F in (GF2, GF4, GF16, GF256, GF2_16, GF2_32, GF2_64, GF2_128)
        check_frobenius(F)
    end
end

@testset "rank-encoded, Conway, pseudo-Conway, AES, GHASH" begin
    for n in (3, 5, 6, 10, 12, 24, 30, 127)
        check_frobenius(nim_field(n); m = 40)
    end
    for n in (4, 6, 8, 12, 15, 20, 64)
        check_frobenius(conway_field(n); m = 40)
    end
    for n in first(pseudo_conway_degrees(), 3)
        check_frobenius(pseudo_conway_field(n); m = 20)
    end
    check_frobenius(GF256_AES)
    check_frobenius(GF2_128_GHASH; m = 40)
end

@testset "syndrome kernel through embed" begin
    # x ∈ ι(E) ⟺ φ_E(x) = 0, with E given by the standard inclusion
    rng = Xoshiro(3)
    for (E, F) in ((GF16, GF2_64), (nim_field(3), nim_field(12)), (conway_field(4), conway_field(12)))
        d = degree(E)
        for _ in 1:50
            e = embed(F, rand(rng, E))
            @test iszero(frobenius_syndrome(e, d))
            @test syndrome_weight(e, d) == 0
            x = rand(rng, F)
            @test syndrome_weight(x + e, d) == syndrome_weight(x, d)   # constant on cosets of E
        end
    end
end

@testset "agreement across representations" begin
    # the Frobenius commutes with the standard inclusions
    rng = Xoshiro(5)
    for (E, F) in ((GF16, GF2_128), (GF256, nim_field(24)), (nim_field(4), conway_field(8)),
                   (conway_field(6), conway_field(12)))
        for _ in 1:30, k in (1, 3, 5)
            x = rand(rng, E)
            @test embed(F, frobenius(x, k)) == frobenius(embed(F, x), k)
        end
    end
end

@testset "level_distance (nimbers)" begin
    rng = Xoshiro(7)
    for F in (GF2, GF4, GF16, GF256, GF2_16, GF2_32, GF2_64, GF2_128)
        n = degree(F)
        K = trailing_zeros(n)
        xs = fb_samples(F, rng, 200)
        for x in xs, j in 0:K
            ℓ = level_distance(x, j)
            @test ℓ isa Int
            @test ℓ == max(0, 8 * sizeof(storagetype(F)) - leading_zeros(bits(x)) - (1 << j))
            @test 0 <= ℓ <= n - (1 << j)
            @test (ℓ == 0) == (minimal_level(x) <= j)
            @test (ℓ == 0) == iszero(frobenius_syndrome(x, 1 << j))  # same subfield
            j < K && @test level_distance(x, j + 1) <= ℓ            # coarser level, smaller
        end
        for _ in 1:50, j in 0:K
            x, y = rand(rng, F), rand(rng, F)
            # ultrametric: the high bits of a sum are the xor of the high bits
            @test level_distance(x + y, j) <= max(level_distance(x, j), level_distance(y, j))
            e = F(rand(rng, 0:((1 << min(1 << j, 62)) - 1)))      # e ∈ level j
            @test level_distance(x + e, j) == level_distance(x, j)
        end
        @test level_distance(F(0), 0) == 0
        @test level_distance(F(1), 0) == 0
    end
    # n = 8: the high-bit length separates F_2 ⊂ F_4 ⊂ F_16 ⊂ F_256 (R7)
    for x in elements(GF256)
        @test [level_distance(x, j) == 0 for j in 0:3] == [minimal_level(x) <= j for j in 0:3]
    end
    @test_throws ArgumentError level_distance(GF16(3), 3)              # level 3 ⊄ GF16
    @test_throws ArgumentError level_distance(GF16(3), -1)
end

@testset "DynNim" begin
    rng = Xoshiro(17)
    for L in (1, 2, 6, 12, 24, 30, 64, 128)
        for _ in 1:(L <= 30 ? 20 : 5)
            a = rand(rng, nim_field(L))
            x = DynNim(a)
            W = typeof(x).parameters[1]
            @test frobenius(x) == x * x
            for k in (0, 1, 2, 5, L - 1, L, L + 3, -1, -L - 1)
                y = frobenius(x, k)
                @test y isa DynNim{W}
                @test nim_degree(y) == L
                @test y == fb_sq(x, mod(k, L))
                @test frobenius(y, -k) == x
            end
            for d in 1:min(L, 12)
                s = frobenius_syndrome(x, d)
                @test s == fb_sq(x, d) + x
                @test iszero(s) == (gcd(d, L) % minimal_degree(x) == 0)
                @test syndrome_weight(x, d) == sum(count_ones, s.r)
            end
            for d in (1, 2, 3, 4, L)                                # same ranks as Nim
                @test syndrome_weight(x, d) == syndrome_weight(a, d)
                @test DynNim(frobenius_syndrome(a, d)) == frobenius_syndrome(x, d)
            end
        end
    end
end
