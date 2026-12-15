# Is the bit-packed GF(2) eliminator worth its specialisation? Compare it with the generic
# field_solve on the package's GF2 at the sizes R4 uses. Best of three runs.
# Run: nix develop .#julia -c julia --project=research/finite_learning research/finite_learning/bench_solve.jl
using FiniteFieldArithmetic, Random, Printf
include(joinpath(@__DIR__, "FiniteLearning.jl"))
using .FiniteLearning
rng = Xoshiro(1)
field_solve(GF2.(UInt8.(rand(rng, Bool, 20, 10))), GF2.(UInt8.(rand(rng, Bool, 20))))
bit_solve(rand(rng, Bool, 20, 10), rand(rng, Bool, 20, 1))
for (m, N) in ((150, 137), (600, 529), (1100, 1000))
    Phi = rand(rng, Bool, m, N); Y = rand(rng, Bool, m, 1)
    P2, Y2 = GF2.(UInt8.(Phi)), GF2.(UInt8.(Y[:, 1]))
    tg = minimum(@elapsed(field_solve(P2, Y2)) for _ in 1:3)
    tb = minimum(@elapsed(bit_solve(Phi, Y)) for _ in 1:3)
    @printf("m = %4d, N = %4d: generic over GF2 %8.4f s, bit-packed %8.4f s, ratio %5.1f\n",
            m, N, tg, tb, tg / tb)
end
