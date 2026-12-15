# Tests for FiniteLearning.jl (the R4 learners), written before the implementation.
# Run: nix develop .#julia -c julia --project=research/finite_learning research/finite_learning/test_r4.jl
using Test, Random, JET
using FiniteFieldArithmetic
include(joinpath(@__DIR__, "FiniteLearning.jl"))
using .FiniteLearning

const rng = Xoshiro(0)

@testset "monomials and features" begin
    @test length(monomials(1, 2)) == 3
    @test length(monomials(2, 2)) == 6
    @test length(monomials(4, 2)) == 15
    @test length(monomials(4, 1)) == 5
    @test monomials(2, 1)[1] == [0, 0]                       # constant first, by degree
    X = rand(rng, GF256, 7, 2)
    mons = monomials(2, 2)
    V = features(X, mons)
    @test size(V) == (7, 6) && eltype(V) == GF256
    j = findfirst(==([1, 1]), mons)
    @test V[:, j] == X[:, 1] .* X[:, 2]
    j = findfirst(==([0, 2]), mons)
    @test V[:, j] == X[:, 2] .* X[:, 2]
end

@testset "Gaussian elimination over GF(2^n)" for F in (GF256, GF2_16)
    for k in (1, 2, 4)
        mons = monomials(k, 2)
        c = rand(rng, F, length(mons))
        X = rand(rng, F, length(mons) + 5, k)
        V = features(X, mons)
        y = V * c
        s, r = field_solve(V, y)
        @test r == length(mons) && s == c
        y[1] += one(F)                                       # inconsistent with the class
        s2, _ = field_solve(V, y)
        @test s2 === nothing || V * s2 != y
    end
    # rank-deficient system: free variables are zero, the solution is consistent
    V = rand(rng, F, 3, 5); y = rand(rng, F, 3)
    s, r = field_solve(V, y)
    @test r == 3 && V * s == y
end

@testset "RANSAC over the field: 20 % corrupted labels" begin
    mons = monomials(2, 1)
    c = rand(rng, GF256, length(mons))
    X = rand(rng, GF256, 60, 2); V = features(X, mons)
    y = V * c
    bad = rand(rng, 60) .< 0.2
    y[bad] .+= GF256.(rand(rng, 1:255, count(bad)))
    s, _ = field_ransac(V, y, rng; trials = 200)
    @test s == c
end

@testset "bit encoding and features" begin
    X = rand(rng, GF2_16, 5, 3)
    B = to_bits(X)
    @test size(B) == (5, 48) && eltype(B) == Bool
    @test from_bits(B, GF2_16) == X
    @test length(bit_monomials(16, 2)) == 1 + 16 + 120
    @test length(bit_monomials(16, 1)) == 17
end

@testset "bit_solve agrees with field_solve over GF2 (dispatch cross-check)" begin
    Phi = rand(rng, Bool, 40, 25); T = rand(rng, Bool, 25, 3)
    Y = (Phi * T) .% 2 .== 1
    Th, r = bit_solve(Phi, Y)
    @test ((Phi * Th) .% 2 .== 1) == Y
    for o in 1:3                                             # same rank and solution as the
        s, r2 = field_solve(GF2.(UInt8.(Phi)), GF2.(UInt8.(Y[:, o])))   # generic eliminator
        @test r2 == r && s == GF2.(UInt8.(Th[:, o]))
    end
end

@testset "the bit learner recovers a field quadratic (F2-degree <= 2)" begin
    mons = monomials(2, 2); c = rand(rng, GF256, length(mons))
    bm = bit_monomials(16, 2)
    X = rand(rng, GF256, length(bm) + 40, 2)
    y = features(X, mons) * c
    Th, r = bit_solve(bit_features(to_bits(X), bm), to_bits(reshape(y, :, 1)))
    @test r == length(bm)
    Xt = rand(rng, GF256, 300, 2)
    @test bit_predict(bit_features(to_bits(Xt), bm), Th, GF256) == features(Xt, mons) * c
end

@testset "bit RANSAC: affine target, 10 % noise" begin
    mons = monomials(1, 1); c = rand(rng, GF256, 2); bm = bit_monomials(8, 1)
    X = rand(rng, GF256, 80, 1); y = features(X, mons) * c
    bad = findall(rand(rng, 80) .< 0.1)
    y[bad] .+= GF256.(rand(rng, 1:255, length(bad)))
    Th, _ = bit_ransac(bit_features(to_bits(X), bm), to_bits(reshape(y, :, 1)), rng; trials = 500)
    Xt = rand(rng, GF256, 200, 1)
    @test bit_predict(bit_features(to_bits(Xt), bm), Th, GF256) == features(Xt, mons) * c
end

@testset "reverse derivative ascent" begin
    θ = falses(3, 2)
    φ = [true, false, true]
    θ2 = rda_step(θ, φ, [true, false])
    @test θ2 == Bool[1 0; 0 0; 1 0]
    @test (φ' * θ2) .% 2 == [0 0]                            # even weight: still wrong (oscillates)
    φ1 = [true, true, true]
    θ3 = rda_step(θ, φ1, [true, false])
    @test (φ1' * θ3) .% 2 == [1 0]
    @test rda_step(θ3, φ1, [true, false]) == θ3              # fixed point once right
    Phi = rand(rng, Bool, 50, 6); Phi[:, 1] .= true
    truth = rand(rng, Bool, 6, 3)
    @test rda_fit(Phi, (Phi * truth) .% 2 .== 1, rng; epochs = 1, init = truth) == truth
end

@testset "MLP learns the identity on 8 bits" begin
    B = to_bits(reshape(GF256.(0:255), :, 1))
    model = mlp_fit(B, B, rng; hidden = 64, epochs = 400)
    @test model(B) == B
end

@testset "JET: no runtime dispatch on the hot paths" begin
    V = rand(rng, GF256, 20, 6); y = rand(rng, GF256, 20)
    @test_opt field_solve(V, y)
    @test_opt features(rand(rng, GF2_16, 8, 2), monomials(2, 2))
    Phi = rand(rng, Bool, 40, 25); Y = rand(rng, Bool, 40, 3)
    @test_opt bit_solve(Phi, Y)
    @test_opt rda_step(falses(3, 2), [true, false, true], [true, false])
end
