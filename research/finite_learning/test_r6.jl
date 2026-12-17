# Checks of the subfield-geometry round (backlog R7–R12; the task list calls the round "R6", hence
# the file name). This file holds the R7 checks; R8–R11 add theirs here.
# Run: nix develop .#julia -c julia --project=research/finite_learning research/finite_learning/test_r6.jl
using Test, Random, JET
using FiniteFieldArithmetic
using FiniteFieldArithmetic: bits, unsafe_frombits
include(joinpath(@__DIR__, "GradedDistance.jl"))
using .GradedDistance

const rng = Xoshiro(7)
divs(n) = [d for d in 1:n if n % d == 0]

# rank-encoded fields of On_2 (n = 8 is the nimber field GF256) and Conway fields as contrast
const RANK_FIELDS = (nim_field(6), GF256, nim_field(12))
const CONWAY_FIELDS = (conway_field(6), conway_field(8), conway_field(12))

@testset "R7: ker φ_d = GF(2^d) ($(F), all d | n)" for F in (RANK_FIELDS..., CONWAY_FIELDS...)
    n = degree(F)
    xs = field_elements(F)
    @test length(xs) == 2^n && allunique(bits.(xs))
    F in RANK_FIELDS && @test all(x -> element_degree(x) == minimal_degree(x), xs)
    for d in divs(n)
        K = [x for x in xs if iszero(frobenius_syndrome(x, d))]
        @test Set(K) == Set(subfield_members(F, d))
        @test length(K) == 2^d
        @test all(x -> syndrome_weight(x, d) == 0, K)
    end
end

@testset "R7: value range and single-bit steps of w_d ($(F))" for F in (RANK_FIELDS..., CONWAY_FIELDS...)
    n = degree(F)
    xs = field_elements(F)
    for d in divs(n)
        w = [syndrome_weight(x, d) for x in xs]
        vals, maxstep = weight_profile(F, d)
        # the step under flipping bit i is bounded by w_d(e_i), by linearity and subadditivity
        bound = [syndrome_weight(unit_vector(F, i), d) for i in 0:(n - 1)]
        @test all(abs(w[(k ⊻ (1 << i)) + 1] - w[k + 1]) <= bound[i + 1]
                  for k in 0:(2^n - 1), i in 0:(n - 1))
        @test maxstep <= maximum(bound)
        # the values lie in [0, |supp W|], W = image of φ_d (dimension n - d)
        cls = image_classes(F, d)
        supp = isempty(cls) ? 0 : sum(length, cls)
        @test supp >= n - d
        @test first(vals) == 0 && last(vals) <= supp
        d == n && @test vals == [0] && maxstep == 0
    end
end

# The measured value sets (regression of results/r7_summary.md, table 1).
@testset "R7: measured value sets" begin
    # rank encoding: W = φ_d(F) is a coordinate subspace and the values are exactly 0:(n-d),
    # except for the cubic subfield d = 3 (n = 6, 12): two coordinates of W agree, the support
    # has n - d + 2 coordinates and the values run to n - d + 1
    for F in RANK_FIELDS, d in divs(degree(F))
        n = degree(F)
        vals, _ = weight_profile(F, d)
        cls = image_classes(F, d)
        if d == 3
            @test vals == 0:(n - d + 1)
            @test sum(length, cls) == n - d + 2
            @test sort(length.(cls)) == [fill(1, n - d); 2]
        else
            @test vals == 0:(n - d)
            @test sum(length, cls; init = 0) == n - d
            @test all(c -> length(c) == 1, cls)
        end
    end
    # Conway fields: values beyond n - d and gaps
    @test weight_profile(conway_field(6), 2)[1] == [0, 2, 4]
    @test last(weight_profile(conway_field(8), 4)[1]) == 6
    @test weight_profile(conway_field(12), 4)[1] == [0; 2:11]
end

@testset "R7: nimber high-bit length separates GF2 ⊂ GF4 ⊂ GF16 ⊂ GF256" begin
    xs = field_elements(GF256)
    for j in 0:3
        @test Set(x for x in xs if level_distance(x, j) == 0) == Set(subfield_members(GF256, 2^j))
        @test maximum(level_distance(x, j) for x in xs) == 8 - 2^j
        @test sort!(unique(level_distance(x, j) for x in xs)) == 0:(8 - 2^j)
    end
    # the levels are strictly nested and every element has a least level with distance 0
    for x in xs
        ℓ = [level_distance(x, j) for j in 0:3]
        @test issorted(ℓ; rev = true) && ℓ[4] == 0
        @test findfirst(iszero, ℓ) - 1 == minimal_level(x)
    end
end

@testset "R7: neighbour correlation, exact formula for F_2-affine maps ($(F))" for F in RANK_FIELDS
    n = degree(F)
    T = storage_type(F)
    xs = field_elements(F)
    for d in divs(n)
        d == n && continue
        id = BitAffine(T[T(1) << i for i in 0:(n - 1)], zero(T))
        for A in (id, (random_bitaffine(rng, T, n) for _ in 1:5)...)
            g = [syndrome_weight(A(x), d) for x in xs]
            @test neighbour_correlation(g, n) ≈ affine_correlation(F, d, A) atol = 1e-10
        end
        # inversion keeps the zero set (it maps GF(2^d) onto itself) ...
        ginv = [syndrome_weight(iszero(x) ? x : inv(x), d) for x in xs]
        @test Set(xs[findall(iszero, ginv)]) == Set(subfield_members(F, d))
        # ... and the correlation is a number in [-1, 1]
        @test -1 <= neighbour_correlation(ginv, n) <= 1
    end
end

# E over uniform invertible L of the exact formula: L e_i is uniform on F \ {0}, and each class
# functional of φ_d is a nonzero functional on F, so E[(-1)^{φ_d(y)[C]}] = -1/(2^n - 1).
@testset "R7: mean correlation over random F_2-affine maps is -1/(2^n - 1) ($(F))" for F in RANK_FIELDS
    n = degree(F)
    T = storage_type(F)
    for d in divs(n)
        d == n && continue
        cls = image_classes(F, d)
        den = sum(length(c)^2 for c in cls)
        κ(y) = sum(length(c)^2 * (isodd(bits(frobenius_syndrome(y, d)) >> first(c)) ? -1 : 1)
                   for c in cls) / den
        @test sum(κ(unsafe_frombits(F, T(k))) for k in 1:(2^n - 1)) / (2^n - 1) ≈ -1 / (2^n - 1) atol = 1e-12
    end
end

@testset "R7: BitAffine and helpers" begin
    T = UInt16
    A = random_bitaffine(rng, T, 12)
    imgs = [A(T(k)) for k in 0:4095]
    @test allunique(imgs) && maximum(imgs) < 4096                 # a bijection of F_2^12
    @test A(T(5)) == A.cols[1] ⊻ A.cols[3] ⊻ A.b
    @test isnan(neighbour_correlation(fill(3, 64), 6))
    @test neighbour_correlation(collect(0:63) .% 2, 6) ≈ 4 / 6     # g = x_0: only i = 0 flips it
    @test_opt neighbour_correlation([syndrome_weight(x, 2) for x in field_elements(GF256)], 8)
end
