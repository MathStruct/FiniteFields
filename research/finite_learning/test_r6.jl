# Checks of the subfield-geometry round (backlog R7–R12; the task list calls the round "R6", hence
# the file name). This file holds the R7, R8 and R9 checks; R10–R11 add theirs here.
# Run: nix develop .#julia -c julia --project=research/finite_learning research/finite_learning/test_r6.jl
using Test, Random, JET
using FiniteFieldArithmetic
using FiniteFieldArithmetic: bits, unsafe_frombits
include(joinpath(@__DIR__, "GradedDistance.jl"))
using .GradedDistance
include(joinpath(@__DIR__, "ControlledDegree.jl"))
using .ControlledDegree
include(joinpath(@__DIR__, "FiniteLearning.jl"))
include(joinpath(@__DIR__, "SubfieldLattice.jl"))
include(joinpath(@__DIR__, "RationalDecoding.jl"))
include(joinpath(@__DIR__, "EvolutionSearch.jl"))
using .SubfieldLattice: subfield_basis, random_over
using .RationalDecoding
using .EvolutionSearch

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

# ------------------------------------------------------------------ R9: rational decoding

const R9_CONFIGS = ((nim_field(6), 2), (nim_field(6), 3), (GF256, 2), (GF256, 4),
                    (nim_field(12), 3), (nim_field(12), 4), (nim_field(12), 6))
"Samples that avoid the poles of Q (Q has coefficients in the subfield, so this is rare)."
regular_samples(rng, F, Q, m) = (xs = random_over(rng, F, degree(F), m);
                                 any(x -> iszero(Q(x)), xs) ? regular_samples(rng, F, Q, m) : xs)

@testset "R9: canonical form and evaluation" begin
    F = GF256
    for _ in 1:20
        P, Q = random_rational(rng, F, 4, 2, 2)
        @test isone(leading_coefficient(Q)) && degree(P) == 2 && degree(Q) == 2
        @test isone(gcd(P, Q))
        h = FieldPoly(random_over(rng, F, 4, 2)) + FieldPoly(F[zero(F), zero(F), one(F)])
        λ = rand(rng, field_elements(F)[2:end])
        @test canonical(λ * P * h, λ * Q * h) == (P, Q)
        for x in field_elements(F)
            q = Q(x)
            @test rational_eval(P, Q, x) == (iszero(q) ? zero(F) : P(x) / q)
        end
        # coefficients stay in GF(16): x^16 = x for each
        @test all(c -> frobenius(c, 4) == c, [coefficients(P); coefficients(Q)])
    end
    @test_throws ArgumentError canonical(FieldPoly(F[one(F)]), zero(FieldPoly{F}))
end

@testset "R9: Möbius maps and their reduced form ($(F), d = $(d))" for (F, d) in R9_CONFIGS
    for _ in 1:5
        c1, c2 = (random_over(rng, F, d, 1)[1] for _ in 1:2)
        (iszero(c1) || iszero(c2)) && continue
        b1, b2 = random_over(rng, F, d, 2)
        f, P, Q = mobius(c1, b1, c2, b2)
        @test isone(gcd(P, Q)) && degree(P) <= 1 && degree(Q) == 1
        x0 = b1 / c1                                          # the pole
        @test iszero(Q(x0)) && f(x0) == b2 && !iszero(P(x0))
        @test all(x -> x == x0 || f(x) == rational_eval(P, Q, x), field_elements(F))
    end
end

@testset "R9: orbit_mass" begin
    for F in (nim_field(6), GF256, nim_field(12)), d in divs(degree(F))
        xs = field_elements(F)
        @test orbit_mass(xs, d) == 2^degree(F)                # the orbits partition F
        x = rand(rng, xs)
        orb = orbit_mass([x], d)
        @test orb == minimal_degree(x) ÷ gcd(minimal_degree(x), d)
        @test orbit_mass([x, frobenius(x, d), x], d) == orb   # conjugates count once
    end
end

# Soundness of the certificates: over random targets and every sample size from 1, a certified
# hypothesis is the target; and none is certified when even full orbits could not reach the bound.
@testset "R9: rational_solve, d known, no poles in the sample ($(F), d = $(d))" for (F, d) in R9_CONFIGS
    n = degree(F)
    for (r1, r2) in ((1, 1), (2, 2), (2, 1), (1, 2)), _ in 1:4
        P, Q = random_rational(rng, F, d, r1, r2)
        for m in 1:(r1 + 2 * r2 + 1)
            xs = regular_samples(rng, F, Q, m)
            ys = [rational_eval(P, Q, x) for x in xs]
            for poles in (:none, :clear, :ransac)
                h = rational_solve(xs, ys, d, r1, r2; poles, rng)
                h === nothing && (@test poles !== :none; continue)    # the strict system always has the target
                @test consistent(h.P, h.Q, xs, ys)
                @test isone(leading_coefficient(h.Q)) && isone(gcd(h.P, h.Q))
                bound = poles === :none ? r1 + r2 : r1 + 2 * r2
                m * (n ÷ d) <= bound && @test !h.certified
                h.certified && @test (h.P, h.Q) == (P, Q)
            end
            # enough samples with full orbits: every mode returns the target, certified
            if m * (n ÷ d) > r1 + 2 * r2 && orbit_mass(xs, d) == m * (n ÷ d)
                for poles in (:none, :clear, :ransac)
                    h = rational_solve(xs, ys, d, r1, r2; poles, rng)
                    @test h !== nothing && h.certified && (h.P, h.Q) == (P, Q)
                end
            end
        end
    end
end

@testset "R9: poles in the sample ($(F), d = $(d))" for (F, d) in R9_CONFIGS
    n = degree(F)
    for _ in 1:4
        c1, c2 = (random_over(rng, F, d, 1)[1] for _ in 1:2)
        (iszero(c1) || iszero(c2)) && continue
        b1, b2 = random_over(rng, F, d, 2)
        f, P, Q = mobius(c1, b1, c2, b2)
        x0 = b1 / c1
        m = ransac_size(n, d, 1, 2) + 3
        xs = [regular_samples(rng, F, Q, m); x0]
        xs = xs[randperm(rng, length(xs))]
        ys = f.(xs)
        @test rational_solve(xs, ys, d, 1, 1; poles = :none) === nothing
        for poles in (:clear, :ransac)
            h = rational_solve(xs, ys, d, 1, 1; poles, rng)
            @test h !== nothing && (h.P, h.Q) == (P, Q)
            @test h.certified == (orbit_mass(filter(x -> x != x0, xs), d) > 3)
        end
    end
    # degree (2, 2): sample every root of Q in F (there may be none)
    for _ in 1:4
        P, Q = random_rational(rng, F, d, 2, 2)
        roots = [x for x in field_elements(F) if iszero(Q(x))]
        xs = [regular_samples(rng, F, Q, 8); roots]
        ys = [rational_eval(P, Q, x) for x in xs]           # 0 at the poles
        isempty(roots) || @test rational_solve(xs, ys, d, 2, 2; poles = :none) === nothing
        for poles in (:clear, :ransac)
            h = rational_solve(xs, ys, d, 2, 2; poles, rng)
            @test h !== nothing && h.certified && (h.P, h.Q) == (P, Q)
        end
    end
end

@testset "R9: rational_srm_solve over the divisor lattice ($(F))" for F in (nim_field(6), GF256, nim_field(12))
    n = degree(F)
    for d in divs(n), (r1, r2) in ((1, 1), (2, 2)), _ in 1:3
        P, Q = random_rational(rng, F, d, r1, r2)
        # the smallest class containing the target: the field generated by its coefficients
        d0 = minimum(e for e in divs(n) if all(c -> frobenius(c, e) == c, [coefficients(P); coefficients(Q)]))
        # m > r1 + 2 r2 distinct samples certify in every class (orbit mass ≥ m), so a certified
        # answer at the first class d' is the target (both lie in the class lcm(d', d0))
        xs = regular_samples(rng, F, Q, r1 + 2 * r2 + 1)
        allunique(xs) || continue
        ys = [rational_eval(P, Q, x) for x in xs]
        for poles in (:none, :clear, :ransac)
            dd, Ph, Qh = rational_srm_solve(xs, ys, r1, r2; poles, rng)
            @test dd == d0 && (Ph, Qh) == (P, Q)
        end
        # and it predicts held-out points
        xt = random_over(rng, F, n, 50)
        _, Ph, Qh = rational_srm_solve(xs, ys, r1, r2; rng)
        @test all(x -> rational_eval(Ph, Qh, x) == rational_eval(P, Q, x), xt)
    end
    xs = random_over(rng, F, n, 6)                         # a target outside every class (1, 1)
    ys = [x^3 + one(F) for x in xs]
    allunique(xs) && @test rational_srm_solve(xs, ys, 1, 1)[1] == 0
end

@testset "R9: GF2_16, d = 4 and 8" begin
    for d in (4, 8)
        P, Q = random_rational(rng, GF2_16, d, 2, 2)
        xs = regular_samples(rng, GF2_16, Q, 4)            # orbit mass 16 (d = 4) or 8 (d = 8) > 6
        ys = [rational_eval(P, Q, x) for x in xs]
        @test orbit_mass(xs, d) == 4 * (16 ÷ d)
        for poles in (:none, :clear, :ransac)
            h = rational_solve(xs, ys, d, 2, 2; poles, rng)
            @test h !== nothing && h.certified && (h.P, h.Q) == (P, Q)
        end
    end
end

@testset "R9: type stability" begin
    P, Q = random_rational(rng, GF256, 4, 1, 1)
    xs = regular_samples(rng, GF256, Q, 3)
    ys = [rational_eval(P, Q, x) for x in xs]
    @test_opt orbit_mass(xs, 4)
    @test_opt target_modules = (RationalDecoding,) canonical(P, Q)
    @test_opt target_modules = (RationalDecoding,) rational_eval(P, Q, xs[1])
end

# ------------------------------------------------------------------ R11: the (1 + λ) ES baseline

const R11_FIELDS = (nim_field(6), GF256)

@testset "R11: mutation of the layer parameters ($(T), n = $(n))" for (T, n) in ((UInt8, 6), (UInt8, 8), (UInt16, 12))
    A = random_bitaffine(rng, T, n)
    mask = n == 8 * sizeof(T) ? typemax(T) : (T(1) << n) - T(1)
    B = mutate(rng, A, 0.0)
    @test B.cols == A.cols && B.b == A.b                    # rate 0: the parent
    C = mutate(rng, A, 1.0)
    @test C.cols == [c ⊻ mask for c in A.cols] && C.b == A.b ⊻ mask
    # every offspring stays inside the n-bit mask, and the parent is untouched
    cols0, b0 = copy(A.cols), A.b
    for _ in 1:50
        D = mutate(rng, A, 0.3)
        @test all(c -> c & ~mask == 0, D.cols) && D.b & ~mask == 0
        @test length(D.cols) == n
    end
    @test A.cols == cols0 && A.b == b0
    # the expected number of flipped bits is rate · n(n + 1)
    flips = [sum(count_ones(c ⊻ d) for (c, d) in zip(A.cols, D.cols)) + count_ones(A.b ⊻ D.b)
             for D in (mutate(rng, A, 0.2) for _ in 1:400)]
    @test abs(sum(flips) / length(flips) - 0.2 * n * (n + 1)) < 0.1 * n * (n + 1)
    @test default_rate(n) == 1 / (n * (n + 1))
end

@testset "R11: the losses ($(F), $(aname))" for F in R11_FIELDS,
                                                (aname, act) in (("inversion", inv_act),
                                                                 ("gate", gate_act(SubfieldSplitting(F, degree(F) ÷ 2))))
    n = degree(F)
    T = storage_type(F)
    xs = random_over(rng, F, n, 24)
    for _ in 1:5
        A = random_bitaffine(rng, T, n)
        ys = layer_map(act, A).(xs)
        @test mismatch_loss(act, A, xs, ys) == 0 && hamming_loss(act, A, xs, ys) == 0
        B = mutate(rng, A, 0.3)
        mm, hw = mismatch_loss(act, B, xs, ys), hamming_loss(act, B, xs, ys)
        @test 0 <= mm <= length(xs)
        @test mm <= hw <= n * mm                            # ≥ 1 and ≤ n wrong bits per mismatch
        @test (mm == 0) == (hw == 0)
    end
end

@testset "R11: the syndrome penalty ($(F), d = $(d))" for (F, d) in ((nim_field(6), 2), (GF256, 4), (nim_field(12), 6))
    n = degree(F)
    T = storage_type(F)
    xs = random_over(rng, F, n, 16)
    A = random_bitaffine(rng, T, n)
    @test syndrome_penalty(A, xs, d) == sum(syndrome_weight(A(x), d) for x in xs)
    @test syndrome_penalty(A, xs, n) == 0                   # φ_n ≡ 0
    # a layer whose columns and shift lie in GF(2^d): the pre-activations do too, penalty 0
    E = [bits(e) for e in subfield_members(F, d)]
    AE = BitAffine(T[rand(rng, E) for _ in 1:n], rand(rng, E))
    @test syndrome_penalty(AE, xs, d) == 0
    @test all(x -> iszero(frobenius_syndrome(AE(x), d)), xs)
end

@testset "R11: the degree fitness is minimised by a constant network ($(F))" for F in R11_FIELDS
    n = degree(F)
    T = storage_type(F)
    xs = field_elements(F)
    const_one = BitAffine(zeros(T, n), one(T))              # A(x) = 1 for all x, σ(1) = 1 ∈ GF(2)
    @test degree_loss(inv_act, const_one, xs) == length(xs)  # minimal_degree ≡ 1, the global minimum
    @test all(A -> degree_loss(inv_act, A, xs) >= length(xs),
              (random_bitaffine(rng, T, n) for _ in 1:10))
    # and it is data-free: it does not see the labels at all
    A = random_bitaffine(rng, T, n)
    @test degree_loss(inv_act, A, xs) == sum(minimal_degree(inv_act(A(x))) for x in xs)
    @test mismatch_loss(inv_act, const_one, xs, layer_map(inv_act, A).(xs)) > 0   # fits no non-constant target
end

@testset "R11: make_fitness ($(F))" for F in R11_FIELDS
    n = degree(F)
    T = storage_type(F)
    d = n ÷ 2
    xs = random_over(rng, F, n, 16)
    A = random_bitaffine(rng, T, n)
    ys = layer_map(inv_act, A).(xs)
    @test make_fitness(:mismatch, inv_act, xs, ys)(A) == 0.0
    @test make_fitness(:hamming, inv_act, xs, ys)(A) == 0.0
    @test make_fitness(:degree, inv_act, xs, ys)(A) == degree_loss(inv_act, A, xs)
    f = make_fitness(:hamming, inv_act, xs, ys; d, alpha = 0.5)
    @test f(A) == 0.5 * syndrome_penalty(A, xs, d)          # the data part vanishes at the target
    @test make_fitness(:hamming, inv_act, xs, ys; d, alpha = 0.0)(A) == 0.0
    @test_throws ArgumentError make_fitness(:nonsense, inv_act, xs, ys)
    @test_throws ArgumentError make_fitness(:hamming, inv_act, xs, ys; alpha = 1.0)   # needs d
    @test_throws ArgumentError make_fitness(:hamming, inv_act, xs, ys; d = n - 1, alpha = 1.0)
end

@testset "R11: es_search invariants ($(F), accept = $(accept))" for F in R11_FIELDS, accept in (:strict, :neutral)
    n = degree(F)
    T = storage_type(F)
    xs = random_over(rng, F, n, 12)
    A = random_bitaffine(rng, T, n)
    ys = layer_map(inv_act, A).(xs)
    fit = make_fitness(:hamming, inv_act, xs, ys)
    solved(B) = mismatch_loss(inv_act, B, xs, ys) == 0
    r = es_search(rng, fit, A; solved, lambda = 4, max_evals = 100, accept)
    @test r.solved && r.evals == 0 && r.gens == 0 && r.fitness == 0.0   # started at the target
    @test r.best.cols == A.cols && r.best.b == A.b
    r = es_search(rng, fit, random_bitaffine(rng, T, n); solved, lambda = 4, max_evals = 40, accept)
    @test r.evals <= 40 + 4 && r.gens <= 11                 # the budget is checked per generation
    @test r.fitness == fit(r.best) && r.fitness <= fit(r.init)
    @test r.solved == solved(r.best)
    @test length(r.trace) == r.gens + 1 && all(<=(0), diff(r.trace))    # non-increasing
    @test_throws ArgumentError es_search(rng, fit, A; solved, lambda = 0)
    @test_throws ArgumentError es_search(rng, fit, A; solved, accept = :nonsense)
end

# The gate landscape at n = 4 is searchable (R11's measurements: 8/8 at 24 samples); inversion at
# n = 6 is not, which is the result, not a flaw of the test.
@testset "R11: es_search recovers a gate layer (nim_field(4))" begin
    F = nim_field(4)
    n = degree(F)
    act = gate_act(SubfieldSplitting(F, 2))
    hits = 0
    for _ in 1:3
        A = random_bitaffine(rng, UInt8, n)
        xs = random_over(rng, F, n, 24)
        ys = layer_map(act, A).(xs)
        solved(B) = mismatch_loss(act, B, xs, ys) == 0
        r = es_search(rng, make_fitness(:hamming, act, xs, ys), random_bitaffine(rng, UInt8, n);
                      solved, lambda = 16, max_evals = 200_000)
        r.solved || continue
        hits += 1
        @test mismatch_loss(act, r.best, xs, ys) == 0
    end
    @test hits >= 2                                          # the Hamming loss gives the search a slope
end

@testset "R11: random_search control (nim_field(4))" begin
    F = nim_field(4)
    xs = random_over(rng, F, 4, 16)
    A = random_bitaffine(rng, UInt8, 4)
    ys = layer_map(inv_act, A).(xs)
    fit = make_fitness(:hamming, inv_act, xs, ys)
    solved(B) = mismatch_loss(inv_act, B, xs, ys) == 0
    r = random_search(rng, fit, UInt8, 4; solved, max_evals = 500)
    @test r.evals <= 500 && r.fitness == fit(r.best) && r.solved == solved(r.best)
end

# A structured layer is x ↦ a x + b with a ∈ E^×, b ∈ E: it maps E into E, and since
# φ_d(a x) = a φ_d(x) for a ∈ E its pre-activations have syndrome weight 0 exactly on E.
@testset "R11: structured layers ($(F), d = $(d))" for (F, d) in ((nim_field(6), 2), (GF256, 4), (nim_field(12), 6))
    E = subfield_members(F, d)
    for _ in 1:5
        A = random_structured_layer(rng, F, d)
        @test syndrome_penalty(A, E, d) == 0
        @test all(x -> A(x) in E, E)
        @test all(x -> iszero(frobenius_syndrome(A(x), d)) == (x in E), field_elements(F))
    end
    @test_throws ArgumentError random_structured_layer(rng, F, degree(F) - 1)
end

@testset "R11: type stability" begin
    F = GF256
    xs = random_over(rng, F, 8, 8)
    A = random_bitaffine(rng, UInt8, 8)
    ys = layer_map(inv_act, A).(xs)
    @test_opt target_modules = (EvolutionSearch,) mismatch_loss(inv_act, A, xs, ys)
    @test_opt target_modules = (EvolutionSearch,) hamming_loss(inv_act, A, xs, ys)
    @test_opt target_modules = (EvolutionSearch,) syndrome_penalty(A, xs, 4)
    @test_opt target_modules = (EvolutionSearch,) mutate(rng, A, 0.1)
end

include("R10.jl")
@testset "R10 pole conventions and recovery" begin
    F = nim_field(4)
    f, P, Q = mobius(one(F), zero(F), one(F), one(F))
    xs = F[0,1,2,3]
    @test rational_srm_solve(xs, f.(xs), 1, 1)[1] == 0
    @test !rational_solve(xs[1:1], f.(xs[1:1]), 4, 1, 1; poles=:none).certified
    @test rational_eval(P,Q,zero(F)) == zero(F)
    @test predict_fraction(:mobius,P,Q,zero(F)) == f(zero(F)) == one(F)
    allx = field_elements(F)
    for kind in (:mobius, :quadratic, :structured, :generic)
        rows = trial(F, 2, kind, 1, allx, [4,16]; budget=16)
        @test length(rows) == (kind === :structured ? 10 : 8)
        @test all(r -> !r.exact || r.fit, rows)
        if kind in (:mobius, :quadratic)
            @test all(r -> r.exact, filter(r -> r.m == 16 && r.method in (:fixed,:lattice), rows))
        end
    end
end

@testset "R10 inner inversion exception" begin
    F = nim_field(4)
    a = (one(F),zero(F),one(F),one(F))
    P,Q = FieldPoly(F[0,1]), FieldPoly(F[1,1])
    @test all(x -> predict_fraction(:inner,P,Q,x) == network(:structured,a,x), field_elements(F))
    @test predict_fraction(:structured,P,Q,zero(F)) != network(:structured,a,zero(F))
end
