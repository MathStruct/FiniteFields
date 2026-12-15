# ADR-0006: expected per-product cost of a rank-encoded F_{2^L}, L > 128 (microbenchmark, not the
# implementation): 3 byte-table linear maps (rank -> internal basis twice, back once) and a W-word
# carry-less product times 3 (the product and a Barrett reduction with two more), W = cld(L, 64).
# Run: nix develop .#julia -c julia -O3 --project=julia/FiniteFieldArithmetic.jl research/dynamic_degree/runtime.jl
using FiniteFieldArithmetic, Random, Printf
const clmul = FiniteFieldArithmetic.clmul64_unchecked
function bytemap!(y::Vector{UInt64}, tab::Array{UInt64,3}, x::Vector{UInt64}, W)
    fill!(y, 0)
    @inbounds for j in 0:(8W - 1)
        b = (x[j >> 3 + 1] >> (8 * (j & 7))) % UInt8
        @simd for w in 1:W
            y[w] ⊻= tab[w, b + 1, j + 1]
        end
    end
    y
end
function polymul!(z::Vector{UInt64}, a, b, W)
    fill!(z, 0)
    @inbounds for i in 1:W, j in 1:W
        p = clmul(a[i], b[j])
        z[i + j - 1] ⊻= p % UInt64
        z[i + j] ⊻= (p >> 64) % UInt64
    end
    z
end
function bench(L; reps = 20_000)
    W = cld(L, 64)
    rng = Xoshiro(1)
    tab = rand(rng, UInt64, W, 256, 8W)
    x, y = rand(rng, UInt64, W), zeros(UInt64, W)
    a, b, z = rand(rng, UInt64, W), rand(rng, UInt64, W), zeros(UInt64, 2W)
    bytemap!(y, tab, x, W); polymul!(z, a, b, W)
    t0 = time_ns(); for _ in 1:reps; bytemap!(y, tab, x, W); x[1] ⊻= y[1]; end; tm = (time_ns() - t0) / reps
    t0 = time_ns(); for _ in 1:reps; polymul!(z, a, b, W); a[1] ⊻= z[1]; end; tp = (time_ns() - t0) / reps
    @printf("L = %5d  W = %3d  one map %8.0f ns  one W-word clmul product %8.0f ns  est. product (3 maps + 3 products) %8.0f ns  table %6.1f MB per map\n",
            L, W, tm, tp, 3tm + 3tp, sizeof(tab) / 2^20)
end
for L in (128, 256, 512, 1155, 2048, 4096); bench(L); end
