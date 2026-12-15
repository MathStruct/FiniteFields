# Tests for SubfieldLattice.jl (the R5 learners), written before the implementation.
# Run: nix develop .#julia -c julia --project=research/finite_learning research/finite_learning/test_r5.jl
using Test, Random, JET
using FiniteFieldArithmetic
using FiniteFieldArithmetic: bits, to_static
include(joinpath(@__DIR__, "FiniteLearning.jl"))
include(joinpath(@__DIR__, "SubfieldLattice.jl"))
using .FiniteLearning, .SubfieldLattice

const rng = Xoshiro(5)
const FIELDS = (nim_field(12), GF2_16)

@testset "subfield bases from On_2 ($(degree(F)))" for F in FIELDS
    n = degree(F)
    for d in divisors_of(n)
        e = subfield_basis(F, d)
        @test length(e) == d && eltype(e) == F
        # the F_2-span of e is closed under products and has minimal degrees dividing d
        for _ in 1:20
            a = sum(e[t] for t in 1:d if rand(rng, Bool); init = zero(F))
            b = sum(e[t] for t in 1:d if rand(rng, Bool); init = zero(F))
            @test d % minimal_degree(a * b) == 0
            @test d % minimal_degree(a + b) == 0
        end
        # linearly independent over F_2: 2^d distinct sums (for small d)
        if d <= 6
            S = Set(sum(e[t] for t in 1:d if isodd(k >> (t - 1)); init = zero(F)) for k in 0:(2^d - 1))
            @test length(S) == 2^d
        end
        # rank encoding: GF(2) and GF(4) are initial segments, so e_1 = 1 and (d even) e_2 = 2
        @test e[1] == one(F)
        iseven(d) && @test bits(e[2]) == 2
        @test all(x -> d % minimal_degree(x) == 0, random_over(rng, F, d, 30))
    end
end

@testset "subfield_solve recovers coefficients in GF(2^d) ($(degree(F)))" for F in FIELDS
    n = degree(F)
    mons = monomials(3, 2)
    N = length(mons)
    for d in divisors_of(n)
        c = random_over(rng, F, d, N)
        m = cld(d * N, n) + 8
        X = rand(rng, F, m, 3)
        V = features(X, mons)
        y = V * c
        ĉ, r = subfield_solve(V, y, d)
        @test ĉ == c && r == d * N
        # a target over GF(2^n) (generic coefficients) is not consistent with a proper subfield
        if d < n
            c2 = rand(rng, F, N)
            X2 = rand(rng, F, N + 4, 3)
            V2 = features(X2, mons)
            ĉ2, _ = subfield_solve(V2, V2 * c2, d)
            @test ĉ2 === nothing
        end
    end
end

@testset "SRM over the divisor lattice ($(degree(F)))" for F in FIELDS
    n = degree(F)
    mons = monomials(2, 2)
    N = length(mons)
    for d in divisors_of(n)
        c = random_over(rng, F, d, N)
        X = rand(rng, F, N + 8, 2)
        V = features(X, mons)
        y = V * c
        dh, ĉ = srm(V, y, divisors_of(n); unique = true)
        @test ĉ == c
        @test d % dh == 0                       # the smallest consistent class containing c
        @test fixed_solve(V, y) == c
    end
end

@testset "F_{2^d}-linear maps ($(degree(F)))" for F in FIELDS
    n = degree(F)
    for d in divisors_of(n)
        a = rand(rng, F, n ÷ d)
        x = rand(rng, F, n + 12)            # spans GF(2^n) over F_2 except with prob. < 2^-11
        y = linearized_eval(a, d, x)
        # F_{2^d}-linear: L(c x) = c L(x) for c in GF(2^d)
        cs = random_over(rng, F, d, 5)
        @test all(linearized_eval(a, d, cs[i] .* x) == cs[i] .* y for i in 1:5)
        â, _ = linearized_solve(x, y, d)
        @test â == a
        dh, â2 = linearized_srm(x, y, divisors_of(n); unique = true)
        @test dh % d == 0 || d % dh == 0
        @test linearized_eval(â2, dh, x) == y
        # the bit-matrix view: the map is F_2-linear with an n × n bit matrix
        @test linearized_eval(a, d, x[1:1] .+ x[2:2]) == linearized_eval(a, d, x[1:1]) .+ linearized_eval(a, d, x[2:2])
    end
end

@testset "type stability of the hot path" begin
    F = nim_field(12)
    mons = monomials(2, 2)
    X = rand(rng, F, 8, 2)
    V = features(X, mons)
    y = V * random_over(rng, F, 4, length(mons))
    @test_opt target_modules = (SubfieldLattice,) subfield_solve(V, y, 4)
end
