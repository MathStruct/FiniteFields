# J16: dense univariate polynomials over a binary field, FieldPoly{F}.
#
# Oracles: the ring axioms on random polynomials; evaluation against Σ c_i x^i
# (mathlib Polynomial.eval_eq_sum_range) and as a ring homomorphism; division with remainder
# a = q b + r, deg r < deg b (EuclideanDomain.div_add_mod, Polynomial.degree_mod_lt); the gcd
# divides both, every common divisor divides it, it is monic (dvd_gcd, Polynomial.monic_normalize);
# Bézout g = s a + t b (EuclideanDomain.gcd_eq_gcd_ab). Agreement with the private gcds: Rabin's
# irreducibility test written with FieldPoly{GF2} against polyfield.jl's is_irreducible_poly, and
# the nimber moduli split into distinct linear factors over their field, as find_root assumes.

using FiniteFieldArithmetic
using FiniteFieldArithmetic: bits, poly_modulus, storagetype, is_irreducible_poly, find_root
using Random, Test

const FP_FIELDS = Any[GF2, GF4, GF16, GF256, GF2_16, GF2_64, GF2_128, nim_field(6), nim_field(12),
                      conway_field(8), conway_field(13), GF256_AES, GF2_128_GHASH]

fp_rand(rng, F, d) = FieldPoly([rand(rng, F) for _ in 0:d])          # degree ≤ d
function fp_rand_exact(rng, F, d)                                     # degree exactly d
    c = [rand(rng, F) for _ in 0:d]
    while iszero(c[end])
        c[end] = rand(rng, F)
    end
    return FieldPoly(c)
end
fp_X(F) = FieldPoly([zero(F), one(F)])
fp_divides(a, b) = iszero(rem(b, a))                                  # a | b, a ≠ 0

@testset "construction, degree, coefficients" begin
    F = GF256
    p = FieldPoly(F[3, 0, 5, 0, 0])                                    # trailing zeros trimmed
    @test degree(p) == 2
    @test p[0] == F(3) && p[1] == zero(F) && p[2] == F(5) && p[7] == zero(F)
    @test leading_coefficient(p) == F(5)
    @test coefficients(p) == F[3, 0, 5]
    @test FieldPoly{F}([3, 0, 5]) == p                                 # integers converted
    @test FieldPoly{F}(F(7)) == FieldPoly(F[7])                        # constants
    @test degree(zero(FieldPoly{F})) == -1
    @test iszero(zero(p)) && iszero(FieldPoly(F[0, 0])) && iszero(FieldPoly(F[]))
    @test degree(one(p)) == 0 && isone(one(FieldPoly{F}))
    @test leading_coefficient(zero(p)) == zero(F)
    @test monic(p) == FieldPoly(F[3, 0, 5] .* inv(F(5)))
    @test isone(leading_coefficient(monic(p)))
    @test iszero(monic(zero(p)))
    @test hash(p) == hash(FieldPoly(F[3, 0, 5]))
    @test p != FieldPoly(F[3, 0, 6])
    # the input vector is copied, not aliased
    v = F[1, 2]
    q = FieldPoly(v)
    v[1] = F(9)
    @test q[0] == F(1)
    @test degree(fp_X(F)^5) == 5
    @test eltype(p) == F
end

@testset "ring axioms on $F" for F in FP_FIELDS
    rng = Xoshiro(16)
    for _ in 1:20
        a, b, c = fp_rand(rng, F, rand(rng, 0:8)), fp_rand(rng, F, rand(rng, 0:8)), fp_rand(rng, F, rand(rng, 0:8))
        λ = rand(rng, F)
        @test a + b == b + a
        @test (a + b) + c == a + (b + c)
        @test a + a == zero(a) && -a == a && a - b == a + b               # characteristic 2
        @test a * b == b * a
        @test (a * b) * c == a * (b * c)
        @test a * (b + c) == a * b + a * c
        @test a * one(a) == a && iszero(a * zero(a))
        @test λ * a == FieldPoly{F}(λ) * a == a * λ
        @test degree(a * b) == (iszero(a) || iszero(b) ? -1 : degree(a) + degree(b))
        @test a^3 == a * a * a && isone(a^0)
        # x ↦ x² is additive (the Frobenius on F[X] as a ring)
        @test (a + b)^2 == a^2 + b^2
    end
end

@testset "evaluation on $F" for F in FP_FIELDS
    rng = Xoshiro(2)
    for _ in 1:20
        a, b = fp_rand(rng, F, rand(rng, 0:8)), fp_rand(rng, F, rand(rng, 0:8))
        x = rand(rng, F)
        @test a(x) == sum((a[i] * x^i for i in 0:degree(a)); init = zero(F))
        @test (a + b)(x) == a(x) + b(x)
        @test (a * b)(x) == a(x) * b(x)
        @test a(zero(F)) == a[0]
    end
    @test zero(FieldPoly{F})(one(F)) == zero(F)
end

@testset "evaluation in an extension field" begin
    # a polynomial over a nimber subfield evaluated at an element of a larger level
    p = FieldPoly(GF16[1, 2, 3])
    x = GF256(0xa7)
    @test p(x) == GF256(1) + GF256(2) * x + GF256(3) * x * x
    # the minimal polynomial of x over GF(2) vanishes at x (here x^8 + x - … from the Frobenius orbit)
    F = GF256
    y = F(0x53)
    m = prod(fp_X(F) - FieldPoly{F}(frobenius(y, k)) for k in 0:(minimal_degree(y) - 1))
    @test all(c -> bits(c) <= 1, coefficients(m))                     # the coefficients lie in GF(2)
    mg = FieldPoly(GF2.(bits.(coefficients(m))))
    @test iszero(mg(y))
end

@testset "division with remainder on $F" for F in FP_FIELDS
    rng = Xoshiro(3)
    for _ in 1:30
        a = fp_rand(rng, F, rand(rng, 0:12))
        b = fp_rand_exact(rng, F, rand(rng, 0:6))
        q, r = divrem(a, b)
        @test q * b + r == a
        @test degree(r) < degree(b)
        @test div(a, b) == q && rem(a, b) == r
        @test a % b == r && a ÷ b == q
        @test divrem(a * b, b) == (a, zero(a))                          # exact division
        @test iszero(rem(a, one(a)))
    end
    a = fp_rand(rng, F, 3)
    @test divrem(a, fp_rand_exact(rng, F, 5)) == (zero(a), a)            # deg a < deg b
    @test_throws DivideError divrem(a, zero(a))
    @test_throws DivideError rem(a, zero(a))
end

@testset "gcd and Bézout on $F" for F in FP_FIELDS
    rng = Xoshiro(4)
    for _ in 1:30
        # a common factor h of known degree, so that the gcd is usually nontrivial
        h = fp_rand_exact(rng, F, rand(rng, 0:4))
        a = h * fp_rand(rng, F, rand(rng, 0:6))
        b = h * fp_rand(rng, F, rand(rng, 0:6))
        g = gcd(a, b)
        if iszero(a) && iszero(b)
            @test iszero(g)
        else
            @test isone(leading_coefficient(g))                           # monic
            @test fp_divides(g, a) && fp_divides(g, b)
            @test fp_divides(monic(h), g)                                 # a common divisor divides the gcd
            @test degree(gcd(div(a, g), div(b, g))) == 0                  # the cofactors are coprime
        end
        @test gcd(a, b) == gcd(b, a) == gcd(a + b * h, b)
        @test gcd(a, zero(a)) == monic(a)
        G, s, t = gcdx(a, b)
        @test G == g
        @test s * a + t * b == G
        # degree bounds of the extended Euclidean algorithm
        if !iszero(a) && !iszero(b)
            @test degree(s) <= max(degree(b) - degree(g) - 1, 0)
            @test degree(t) <= max(degree(a) - degree(g) - 1, 0)
        end
    end
    @test iszero(gcd(zero(FieldPoly{F}), zero(FieldPoly{F})))
    @test gcdx(zero(FieldPoly{F}), zero(FieldPoly{F})) ==
          (zero(FieldPoly{F}), one(FieldPoly{F}), zero(FieldPoly{F}))
    # X^(2^n) - X is the product of X - c over all c ∈ F (for small F, checked by evaluation)
    if degree(F) <= 8
        X = fp_X(F)
        P = X^(1 << degree(F)) - X
        @test all(c -> iszero(P(c)), elements(F))
        @test gcd(P, X - FieldPoly{F}(F(1))) == X + one(X)
    end
end

@testset "powermod" begin
    rng = Xoshiro(5)
    for F in (GF2, GF256, nim_field(12), conway_field(13)), _ in 1:10
        a = fp_rand(rng, F, 6)
        m = fp_rand_exact(rng, F, rand(rng, 1:5))
        for k in (0, 1, 2, 7, 33)
            @test powermod(a, k, m) == rem(a^k, m)
        end
    end
    @test_throws DomainError powermod(fp_X(GF2), -1, fp_X(GF2) + one(FieldPoly{GF2}))
end

# Rabin's test (as in polyfield.jl): f of degree n is irreducible over GF(2) iff
# X^(2^n) ≡ X (mod f) and gcd(f, X^(2^(n/p)) - X) = 1 for every prime p | n.
function fp_rabin(n, low)
    F = GF2
    f = FieldPoly([F(isodd(low >> i)) for i in 0:(n - 1)]) + fp_X(F)^n
    X = fp_X(F)
    xp(k) = powermod(X, big(2)^k, f)
    xp(n) == rem(X, f) || return false
    return all(p -> n % p != 0 || !isprime_small(p) || degree(gcd(f, xp(n ÷ p) - X)) == 0, 2:n)
end
isprime_small(p) = p >= 2 && all(q -> p % q != 0, 2:isqrt(p))

@testset "agreement with the private gcds" begin
    # polyfield.jl: Rabin's test over GF(2) bit patterns, every polynomial of degree ≤ 9
    for n in 1:9, low in 0:((1 << n) - 1)
        @test fp_rabin(n, low) == is_irreducible_poly(n, low)
    end
    # nimber_fast.jl (find_root, Cantor–Zassenhaus): the modulus f of the polynomial basis
    # splits into distinct linear factors over its nimber field, gcd(f, X^(2^n) - X) = f, and
    # the root find_root returns is one of them
    for F in (GF2_16, GF2_32)
        n = degree(F)
        exps = poly_modulus(storagetype(F))
        f = fp_X(F)^n + sum(fp_X(F)^e for e in exps)
        X = fp_X(F)
        @test gcd(f, powermod(X, big(2)^n, f) - X) == f
        @test gcd(f, FieldPoly{F}(F(7)) * f) == f
        r = F(find_root(F, exps))
        @test iszero(f(r))
        @test iszero(rem(f, X - FieldPoly{F}(r)))
    end
end

@testset "printing" begin
    @test string(FieldPoly(GF256[0xca, 0x53, 0x01])) == "0x01*x^2 + 0x53*x + 0xca"
    @test string(FieldPoly(GF256[0, 0, 0x01])) == "0x01*x^2"
    @test string(zero(FieldPoly{GF256})) == "0"
    @test string(FieldPoly(GF16[0x3])) == "0x3"
    @test repr(FieldPoly(GF256[0x02, 0x01])) == "FieldPoly{GF256}(0x01*x + 0x02)"
end

@testset "J16b large products and reductions" begin
    rng = Xoshiro(1602)
    for F in (GF2_64, GF2_128), d in (190, 191, 192, 382, 383, 384, 1024)
        b = fp_rand_exact(rng, F, d)
        for a in (FieldPoly(F[one(F), zero(F), rand(rng, F)]), fp_rand_exact(rng, F, d))
            v = zeros(F, degree(a) + d + 1)
            for i in 0:degree(a), j in 0:d
                v[i + j + 1] += a[i] * b[j]
            end
            p = FieldPoly(v)
            @test a * b == b * a == p
            r = fp_rand_exact(rng, F, d - 1)
            @test divrem(p + r, b) == (a, r)
            @test rem(p, monic(b)) == zero(b)
            @test gcd(p, b) == monic(b)
            @test gcd(b, p + b + one(b)) == one(b)
        end
    end
    # Build Euclid's remainder sequence backwards. Three divisors use the
    # same scratch table before the degree drops below the cutoff.
    for (F, cutoff) in ((GF2_64, 192), (GF2_128, 384))
        g = fp_rand_exact(rng, F, cutoff - 1)
        a, b = fp_rand_exact(rng, F, 1) * g, g
        for _ in 1:3
            a, b = fp_rand_exact(rng, F, 1) * a + b, a
        end
        @test gcd(a, b) == monic(g)
    end
end
