# Checks of the subfield-geometry round (backlog R7–R12; the task list calls the round "R6", hence
# the file name). This file holds the R7 and R8 checks; R9–R11 add theirs here.
# Run: nix develop .#julia -c julia --project=research/finite_learning research/finite_learning/test_r6.jl
using Test, Random, JET
using FiniteFieldArithmetic
using FiniteFieldArithmetic: bits, unsafe_frombits
include(joinpath(@__DIR__, "GradedDistance.jl"))
using .GradedDistance
include(joinpath(@__DIR__, "ControlledDegree.jl"))
using .ControlledDegree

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

# --- R8: the transverse gate as a controlled-degree activation, and the norm readout -------------

# (field, d): n = 6 with d = 2 (n/d odd: trace-kernel complement) and d = 3 (n/d even: coordinate
# complement), n = 8 (nimber upper bits) for every proper d, Conway fields as contrast.
const GATE_CONFIGS = ((nim_field(6), 2), (nim_field(6), 3), (GF256, 1), (GF256, 2), (GF256, 4),
                      (conway_field(6), 2), (conway_field(6), 3), (conway_field(8), 4))
subfield_type(F, d) = F <: PolyElement ? conway_field(d) : nim_field(d)

@testset "R8: max_run and random_bitaffine_rank" begin
    @test max_run(0x00) == 0 && max_run(0x01) == 1 && max_run(0b01101110) == 3 && max_run(0xff) == 8
    @test max_run(UInt16(0b1011)) == 2
    for r in 0:8
        A = random_bitaffine_rank(rng, UInt8, 8, r)
        @test GradedDistance.gf2_rank(A.cols) == r
        @test length(unique(A(UInt8(k)) for k in 0:255)) == 2^r
    end
end

@testset "R8: the transverse gate fixes E and contracts the transverse weight ($(F), d = $(d))" for (F, d) in GATE_CONFIGS
    n = degree(F)
    S = SubfieldSplitting(F, d)
    @test S.kind === (isodd(n ÷ d) ? :trace : :coordinate)
    E = Set(subfield_members(F, d))
    for x in field_elements(F)
        y = transverse_gate(S, x)
        c = transverse_coordinates(S, x)
        @test first(split_subfield(S, y)) == first(split_subfield(S, x))   # E-component kept
        x in E && @test y == x                                             # E fixed pointwise
        # one step removes the top bit of every run of ones: w′ = w − #runs ≤ w − 1 off E
        runs = count_ones(c & ~(c >> 1))
        @test transverse_weight(S, y) == transverse_weight(S, x) - runs
        @test gate_steps(S, x) == max_run(c)                               # E reached after the longest run
    end
    M = contraction_table(S, F)
    @test sum(M) == 2^n && M[1, 1] == 2^d                                  # weight 0 exactly on E
    @test all(M[i + 1, j + 1] == 0 for i in 1:(n - d) for j in i:(n - d))   # strictly contracting off E
    @test M[2, 1] == sum(M[2, :])                                          # the weight-1 shell lands in E
    S.kind === :coordinate && F <: Nim && ispow2(d) && @test all(isone(count_ones(bits(b))) && bits(b) >= (1 << d)
                                                     for b in last(splitting_bases(S)))   # nimber upper bits
end

@testset "R8: algebraic degree of the iterated gate is min(t + 1, ·) ($(F), d = $(d))" for (F, d) in GATE_CONFIGS
    n = degree(F)
    S = SubfieldSplitting(F, d)
    m = n - d
    for t in 1:(m + 1)
        # σ^t keeps x_E and sends c_i to c_i c_{i+1} ⋯ c_{i+t}: degree t + 1 while t + 1 ≤ n − d,
        # afterwards the linear projection onto E
        @test algebraic_degree(x -> gate_power(S, x, t), F) == (t + 1 <= m ? t + 1 : 1)
    end
end

@testset "R8: deg N_{F/E} = n/d for every d | n ($(F))" for F in (RANK_FIELDS..., CONWAY_FIELDS...)
    n = degree(F)
    xs = field_elements(F)
    for d in divs(n)
        E = subfield_type(F, d)
        @test algebraic_degree(x -> field_norm(E, x), F) == n ÷ d
        # the norm as a readout: onto E, every nonzero fibre of size (2^n − 1)/(2^d − 1)
        counts = Dict{E, Int}()
        for x in xs
            v = field_norm(E, x)
            counts[v] = get(counts, v, 0) + 1
        end
        @test length(counts) == 2^d && counts[zero(E)] == 1
        @test all(c == (2^n - 1) ÷ (2^d - 1) for (v, c) in counts if !iszero(v))
    end
end

@testset "R8: readout N_{F/E}(Ax + b), E = GF(16) ($(F))" for F in (GF256, nim_field(12), conway_field(8), conway_field(12))
    n = degree(F)
    k = n ÷ 4
    E = subfield_type(F, 4)
    T = storage_type(F)
    N(x) = field_norm(E, x)
    for _ in 1:5
        A = random_bitaffine(rng, T, n)                       # full rank: degree exactly k
        @test algebraic_degree(x -> N(A(x)), F) == k
        a, b = rand(rng, field_elements(F)[2:end]), rand(rng, field_elements(F))
        @test algebraic_degree(x -> N(a * x + b), F) == k     # F-affine
    end
    for r in 0:n, _ in 1:2                                    # any rank: degree ≤ min(k, r)
        A = random_bitaffine_rank(rng, T, n, r)
        @test algebraic_degree(x -> N(A(x)), F) <= min(k, r)
    end
end

@testset "R8: controlled degree through layers (GF256, d = 4)" begin
    S = SubfieldSplitting(GF256, 4)
    σ(x) = transverse_gate(S, x)
    for t in 1:3, _ in 1:3
        As = [random_bitaffine(rng, UInt8, 8) for _ in 1:t]
        @test algebraic_degree(layered(σ, As), GF256) <= 2^t
        @test algebraic_degree(x -> field_norm(GF16, layered(σ, As)(x)), GF256) <= min(8, 2^(t + 1))
    end
end
