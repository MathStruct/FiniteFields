# Bulk and array operations for polynomial-basis fields (backlog J1a): random sampling of arrays,
# broadcasting, multiplication by a fixed constant (`MulBy`, `ConstMulStrategy` in `c .* a`), and
# matrix products (`matmul!`, `*`, `mul!` with `ScalarMatMul`, `TableMatMul`, `CLMulMatMul`,
# `BitslicedMatMul`, `BySizeMatMul`).
#
# Independent oracle: BigInt carry-less polynomial multiplication modulo x^N + F, using none of
# the package's multiplication, table, CLMul, or bitsliced paths.

using FiniteFieldArithmetic
using FiniteFieldArithmetic: bits, storagetype, field_modulus, max_bits, mul, default_strategy,
    MulTable, LogTable, CLMul, has_pclmul,
    ConstMulStrategy, ScalarConstMul, LazyMulBy, const_mul_broadcasted, default_constmul_strategy,
    mulby_threshold,
    MatMulStrategy, ScalarMatMul, TableMatMul, CLMulMatMul, BitslicedMatMul, BySizeMatMul,
    bitsliced_threshold, matmul!, default_matmul_strategy, clmul_by_columns, clmul_columns_add!,
    clmul_transposed_add!
using LinearAlgebra, Random, Test

rng = Xoshiro(20261223)

const POLY_BULK_FIELDS = (
    poly_field(1, 0x00),
    conway_field(Val(1)),
    conway_field(Val(3)),
    conway_field(Val(7)),
    conway_field(Val(8)),
    GF256_AES,
    conway_field(Val(9)),
    conway_field(Val(12)),
    conway_field(Val(16)),
    conway_field(Val(17)),
    conway_field(Val(32)),
    conway_field(Val(33)),
    conway_field(Val(64)),
    conway_field(Val(65)),
    conway_field(Val(69)),
    conway_field(Val(127)),
    pseudo_conway_field(Val(128)),
    GF2_128_GHASH,
)

# Representative subset covering every storage type, power-of-2 & non-power-of-2, filling & non-filling.
const POLY_BULK_SAMPLE = (
    conway_field(Val(1)),
    conway_field(Val(3)),
    conway_field(Val(8)),
    GF256_AES,
    conway_field(Val(12)),
    conway_field(Val(16)),
    conway_field(Val(17)),
    conway_field(Val(32)),
    conway_field(Val(33)),
    conway_field(Val(64)),
    conway_field(Val(65)),
    conway_field(Val(127)),
    GF2_128_GHASH,
)

# Independent BigInt oracle for multiplication in GF(2)[x]/(x^N + F).
function poly_refmul(a::P, b::P) where {N, T, F, P <: PolyElement{N, T, F}}
    pa, pb = big(bits(a)), big(bits(b))
    prod = big(0)
    while !iszero(pb)
        isodd(pb) && (prod = xor(prod, pa))
        pa <<= 1
        pb >>= 1
    end
    modp = (big(1) << N) | big(F)
    while !iszero(prod)
        d = ndigits(prod; base = 2) - 1
        d < N && break
        prod = xor(prod, modp << (d - N))
    end
    return P(prod % T)
end

function poly_refmatmul(A::AbstractMatrix{P}, B::AbstractVecOrMat{P}) where {P <: PolyElement}
    C = zeros(P, size(A, 1), size(B, 2))
    for i in axes(A, 1), j in axes(B, 2), k in axes(A, 2)
        C[i, j] += poly_refmul(A[i, k], B[k, j])
    end
    return B isa AbstractVector ? vec(C) : C
end

function poly_samples(P, n)
    x = rand(rng, P, n)
    n >= 3 && (x[1] = zero(P); x[2] = one(P); x[3] = P(max_bits(P)))
    return x
end

function poly_strategies(P)
    N = degree(P)
    s = MatMulStrategy[ScalarMatMul(CLMul()), TableMatMul(), CLMulMatMul(), BitslicedMatMul(),
                       BySizeMatMul(CLMulMatMul(), BitslicedMatMul(), 5)]
    N <= 8 && push!(s, ScalarMatMul(MulTable()))
    N <= 16 && push!(s, ScalarMatMul(LogTable()))
    return Tuple(s)
end

function with_poly_constmul(f, ::Type{P}, s::ConstMulStrategy) where {P}
    @eval FiniteFieldArithmetic.default_constmul_strategy(::Type{$P}) = $s
    try
        return Base.invokelatest(f)
    finally
        Base.delete_method(which(FiniteFieldArithmetic.default_constmul_strategy, (Type{P},)))
    end
end

pb_left(c, a) = c .* a
pb_right(a, c) = a .* c
pb_fused(out, c, a, b) = (out .= c .* a .+ b; out)
pb_into(out, c, a) = (out .= c .* a; out)
pb_lazyarg(c, a, b) = c .* (a .+ b)
pb_nested(c, d, a) = d .* (c .* a)
pb_star(c, a) = c * a

@testset "random arrays, $P" for P in POLY_BULK_FIELDS
    T = storagetype(P)
    x = rand(Xoshiro(7), P, 1000)
    @test x isa Vector{P} && length(x) == 1000
    @test x == rand(Xoshiro(7), P, 1000)
    @test all(v -> bits(v) <= max_bits(P), x)
    M = rand(rng, P, 3, 4)
    @test M isa Matrix{P} && size(M) == (3, 4)
    v = zeros(P, 20)
    rand!(rng, view(v, 2:2:20))
    @test all(iszero, v[1:2:20])
    if degree(P) <= 8
        @test length(unique(rand(rng, P, 4000))) == 1 << degree(P)
    end
    if degree(P) >= 8
        y = bits.(rand(rng, P, 200))
        @test reduce(|, y) == max_bits(P)
        @test reduce(&, y) == zero(T)
    end
end

@testset "broadcasting, $P" for P in POLY_BULK_SAMPLE
    a, b = poly_samples(P, 100), poly_samples(P, 100)
    c = rand(rng, P)
    @test a .* b == poly_refmul.(a, b)
    @test c .* a == poly_refmul.(Ref(c), a)
    @test a .+ b == [x + y for (x, y) in zip(a, b)]
    @test a .^ 3 == [poly_refmul(x, poly_refmul(x, x)) for x in a]
    nz = filter(!iszero, a)
    @test all(isone, nz .* inv.(nz))
    @test sum(a) == foldl(+, a; init = zero(P))
    out = similar(a)
    f!(out, a, b, c) = (out .= a .* b .+ c; out)
    f!(out, a, b, c)
    @test (@allocated f!(out, a, b, c)) == 0
    @test out == poly_refmul.(a, b) .+ c
    @test isbitstype(P)
end

@testset "MulBy, $P" for P in POLY_BULK_FIELDS
    T = storagetype(P)
    nbytes = cld(degree(P), 8)
    # Private inner constructor (#2): cannot pass an unchecked table
    @test_throws MethodError MulBy{P, T}(one(P), zeros(T, 1, 1))
    @test_throws MethodError MulBy{P, T}(one(P), zeros(T, 256, nbytes))
    consts = degree(P) <= 3 ? collect(elements(P)) : [zero(P), one(P), P(max_bits(P)), poly_samples(P, 5)...]
    xs = degree(P) <= 8 ? collect(elements(P)) : poly_samples(P, 300)
    for c in consts
        m = MulBy(c)
        @test size(m.tab) == (256, nbytes)
        @test m.(xs) == poly_refmul.(Ref(c), xs)
        x1, x2 = rand(rng, P), rand(rng, P)
        @test m(x1 + x2) == m(x1) + m(x2)
    end
end

@testset "ConstMulStrategy (c .* a), $P" for P in POLY_BULK_SAMPLE
    N = degree(P)
    @test default_constmul_strategy(P) isa ConstMulStrategy
    @test mulby_threshold(P) isa Int && mulby_threshold(P) >= 0
    @test LazyMulBy(P) === LazyMulBy(mulby_threshold(P))
    @test default_constmul_strategy(P) === ((9 <= N <= 96) ? LazyMulBy(P) : ScalarConstMul())
    # Default dot syntax agrees with oracle across short and long lengths
    c = rand(rng, P)
    for n in (0, 1, 7, 100, 1000)
        a = poly_samples(P, n)
        @test c .* a == poly_refmul.(Ref(c), a)
        @test a .* c == poly_refmul.(Ref(c), a)
    end
    for s in (ScalarConstMul(), LazyMulBy(0), LazyMulBy(typemax(Int)), LazyMulBy(50))
        with_poly_constmul(P, s) do
            for n in (0, 1, 7, 49, 50, 300)
                a, b = poly_samples(P, n), poly_samples(P, n)
                c, d = rand(rng, P), rand(rng, P)
                ref = poly_refmul.(Ref(c), a)
                @test pb_left(c, a) == ref
                @test pb_left(c, a) isa Vector{P}
                @test pb_right(a, c) == ref
                @test pb_fused(similar(a), c, a, b) == ref .+ b
                @test pb_into(similar(a), c, a) == ref
                @test pb_lazyarg(c, a, b) == poly_refmul.(Ref(c), a .+ b)
                @test pb_nested(c, d, a) == poly_refmul.(Ref(d), ref)
                @test pb_star(c, a) == ref
                M = reshape(rand(rng, P, 3n), 3, n)
                @test pb_left(c, M) == poly_refmul.(Ref(c), M)
                @test pb_left(zero(P), a) == zeros(P, n)
                @test pb_left(one(P), a) == a
            end
        end
    end
    # Result length decides (short vector + wide matrix)
    v, W = rand(rng, P, 3), rand(rng, P, 3, 100)
    with_poly_constmul(P, LazyMulBy(300)) do
        @test c .* v .+ W == poly_refmul.(Ref(c), v) .+ W
    end
    # Allocations
    a, b, out = rand(rng, P, 1000), rand(rng, P, 1000), Vector{P}(undef, 1000)
    tabbytes = 256 * cld(degree(P), 8) * sizeof(storagetype(P))
    for (s, limit) in ((ScalarConstMul(), 0), (LazyMulBy(typemax(Int)), 0),
                       (LazyMulBy(0), tabbytes + 256))
        with_poly_constmul(P, s) do
            pb_fused(out, c, a, b); pb_into(out, c, a)
            @test (@allocated pb_fused(out, c, a, b)) <= limit
            @test (@allocated pb_into(out, c, a)) <= limit
        end
    end
end

@testset "matrix products, $P" for P in POLY_BULK_FIELDS
    @test default_matmul_strategy(P) isa MatMulStrategy
    strats = poly_strategies(P)
    shapes = ((1, 1, 1), (7, 5, 3), (4, 9, 6), (16, 16, 16), (0, 3, 2), (3, 0, 2), (3, 2, 0))
    for (m, p, q) in shapes
        A = reshape(poly_samples(P, m * p), m, p)
        B = reshape(poly_samples(P, p * q), p, q)
        R = poly_refmatmul(A, B)
        @test A * B == R
        for s in strats
            C = fill(one(P), m, q)
            @test matmul!(s, C, A, B) === C
            @test C == R
        end
        x = poly_samples(P, p)
        rx = poly_refmatmul(A, x)
        @test A * x == rx
        for s in strats
            cx = fill(one(P), m)
            @test matmul!(s, cx, A, x) === cx
            @test cx == rx
        end
    end
    A, B, C = rand(rng, P, 6, 6), rand(rng, P, 6, 6), rand(rng, P, 6, 6)
    @test (A * B) * C == A * (B * C)
    Id = [i == j ? one(P) : zero(P) for i in 1:6, j in 1:6]
    @test A * Id == A && Id * A == A
    # mul!(C, A, B, α, β) for matrices and vectors (incl. mixed Bool/field scalars & empty shapes)
    C0 = rand(rng, P, 6, 6)
    @test mul!(copy(C0), A, B, true, true) == A * B + C0
    @test mul!(copy(C0), A, B, true, false) == A * B
    @test mul!(copy(C0), A, B, false, true) == C0
    α, β = rand(rng, P), rand(rng, P)
    @test mul!(copy(C0), A, B, α, β) == poly_refmul.(A * B, Ref(α)) + poly_refmul.(C0, Ref(β))
    @test mul!(copy(C0), A, B, true, β) == A * B + poly_refmul.(C0, Ref(β))
    @test mul!(copy(C0), A, B, α, true) == poly_refmul.(A * B, Ref(α)) + C0
    @test mul!(copy(C0), A, B, false, β) == poly_refmul.(C0, Ref(β))
    @test mul!(zeros(P, 0, 3), zeros(P, 0, 2), zeros(P, 2, 3), α, β) == zeros(P, 0, 3)
    @test mul!(zeros(P, 3, 2), zeros(P, 3, 0), zeros(P, 0, 2), α, β) == zeros(P, 3, 2)
    x0, y0 = rand(rng, P, 6), rand(rng, P, 6)
    @test mul!(copy(y0), A, x0, true, true) == A * x0 + y0
    @test mul!(copy(y0), A, x0, α, β) == poly_refmul.(A * x0, Ref(α)) + poly_refmul.(y0, Ref(β))
    @test mul!(copy(y0), A, x0, true, β) == A * x0 + poly_refmul.(y0, Ref(β))
    @test mul!(copy(y0), A, x0, α, true) == poly_refmul.(A * x0, Ref(α)) + y0
    # Strided non-contiguous views
    Av = view(rand(rng, P, 9, 8), 1:2:9, 2:7)
    Bv = view(rand(rng, P, 6, 12), :, 1:3:12)
    Rv = poly_refmatmul(Av, Bv)
    @test Av * Bv == Rv
    for s in strats
        @test matmul!(s, similar(Av, 5, 4), Av, Bv) == Rv
    end
    @test_throws DimensionMismatch matmul!(TableMatMul(), zeros(P, 2, 2), zeros(P, 2, 3), zeros(P, 2, 2))
    @test_throws ArgumentError matmul!(CLMulMatMul(), A, A, B)
    @test_throws ArgumentError matmul!(CLMulMatMul(), B, A, B)
    M_ov = rand(rng, P, 5, 5)
    @test_throws ArgumentError matmul!(CLMulMatMul(), view(M_ov, 1:4, 1:4), view(M_ov, 2:5, 2:5),
                                       rand(rng, P, 4, 4))
end

@testset "CLMulMatMul, both paths and views, $P" for P in POLY_BULK_SAMPLE
    ref(A, B) = matmul!(ScalarMatMul(default_strategy(P)), similar(A, size(A, 1), size(B, 2)), A, B)
    for (m, p) in ((65, 130), (1, 50), (50, 1), (0, 4), (4, 0))
        A = rand(rng, P, m, p)
        x = rand(rng, P, p)
        p >= 3 && (x[1] = zero(P); x[end] = zero(P); x[2] = one(P))
        R = vec(ref(A, reshape(x, p, 1)))
        @test matmul!(CLMulMatMul(), fill(one(P), m), A, x) == R
        @test A * x == R
        for q in (1, 2, 3)
            B = q == 1 ? x : rand(rng, P, p, q)
            RB = q == 1 ? R : ref(A, B)
            if has_pclmul()
                for f! in (clmul_columns_add!, clmul_transposed_add!)
                    C = q == 1 ? fill(one(P), m) : fill(one(P), m, q)
                    @test f!(C, A, B) === C
                    @test C == RB .+ one(P)
                end
            end
            q > 1 && @test matmul!(CLMulMatMul(), similar(A, m, q), A, B) == RB
        end
    end
    # Strided non-contiguous views for matrix × vector
    Ap = rand(rng, P, 41, 60)
    A, x = view(Ap, 2:2:40, 1:3:60), view(rand(rng, P, 45), 1:2:40)
    cp = rand(rng, P, 50)
    cp0 = copy(cp)
    c = view(cp, 1:2:40)
    R = vec(ref(collect(A), reshape(collect(x), :, 1)))
    @test matmul!(CLMulMatMul(), c, A, x) == R
    @test cp[2:2:50] == cp0[2:2:50] && cp[41:end] == cp0[41:end]
    @test A * x == R
    if has_pclmul()
        c = view(fill!(cp, zero(P)), 1:2:40)
        @test clmul_columns_add!(c, A, x) == R
        # Column path allocates only the per-row accumulators (≤ 48 B/row), no transposed copy of A
        m_alloc = 256
        Aa, xa, ca = rand(rng, P, m_alloc, 128), rand(rng, P, 128), Vector{P}(undef, m_alloc)
        @test clmul_by_columns(P, m_alloc, 128, 1)
        matmul!(CLMulMatMul(), ca, Aa, xa)
        @test (@allocated matmul!(CLMulMatMul(), ca, Aa, xa)) <= 48 * m_alloc + 512
    end
end

@testset "CLMulMatMul without PCLMULQDQ (PolyElement)" begin
    hw = FiniteFieldArithmetic.PCLMUL[]
    try
        FiniteFieldArithmetic.PCLMUL[] = false
        for P in (conway_field(Val(3)), GF256_AES, conway_field(Val(12)), conway_field(Val(64)),
                  conway_field(Val(65)), GF2_128_GHASH)
            A, B = rand(rng, P, 5, 7), rand(rng, P, 7, 4)
            @test matmul!(CLMulMatMul(), similar(A, 5, 4), A, B) == poly_refmatmul(A, B)
        end
    finally
        FiniteFieldArithmetic.PCLMUL[] = hw
    end
end

@testset "BitslicedMatMul, block boundaries and larger sizes, $P" for P in POLY_BULK_SAMPLE
    ref(A, B) = matmul!(ScalarMatMul(default_strategy(P)), similar(A, size(A, 1), size(B, 2)), A, B)
    for (m, p, q) in ((1, 64, 256), (65, 129, 257), (2, 63, 255), (5, 1, 1), (64, 64, 64))
        A, B = rand(rng, P, m, p), rand(rng, P, p, q)
        R = ref(A, B)
        C = fill(one(P), m, q)
        @test matmul!(BitslicedMatMul(), C, A, B) == R
        x = rand(rng, P, p)
        @test matmul!(BitslicedMatMul(), similar(x, m), A, x) == vec(ref(A, reshape(x, p, 1)))
    end
    A1, A2, B = rand(rng, P, 9, 70), rand(rng, P, 9, 70), rand(rng, P, 70, 11)
    s = BitslicedMatMul()
    mm(X, Y) = matmul!(s, similar(X, size(X, 1), size(Y, 2)), X, Y)
    @test mm(A1 + A2, B) == mm(A1, B) + mm(A2, B)
    @test mm(permutedims(B), permutedims(A1)) == permutedims(mm(A1, B))
    # Larger size crossing several 64-bit / 256-bit blocks
    m, p, q = 130, 260, 70
    Al, Bl = rand(rng, P, m, p), rand(rng, P, p, q)
    @test matmul!(BitslicedMatMul(), similar(Al, m, q), Al, Bl) == ref(Al, Bl)
end

# Non-commutative dummy type to verify lazy broadcasts preserve operand order on both sides.
struct NonCommTag end
Base.:*(::NonCommTag, ::PolyElement) = 1
Base.:*(::PolyElement, ::NonCommTag) = 2

@testset "MulBy fallback and lazy mixed-type operand order" begin
    for P in (conway_field(Val(12)), conway_field(Val(32)), conway_field(Val(64)))
        c = one(P)
        m = MulBy(c)
        @test m(NonCommTag()) == 2
        @test FiniteFieldArithmetic.RightMulBy(m)(NonCommTag()) == 1
        for n in (1, 10, 512)
            xs = fill(NonCommTag(), n)
            @test all(==(1), xs .* c)
            @test all(==(1), identity.(xs) .* c)
            @test all(==(2), c .* xs)
            @test all(==(2), c .* identity.(xs))
        end
    end
end

@testset "direct plane packing round trips (incl. padded high-half degree 69)" begin
    for P in (conway_field(Val(1)), conway_field(Val(3)), conway_field(Val(17)),
              conway_field(Val(64)), conway_field(Val(65)), conway_field(Val(69)),
              conway_field(Val(127)), GF2_128_GHASH)
        n = degree(P)
        buf = poly_samples(P, 64)
        planes = Vector{UInt64}(undef, n)
        out = Vector{P}(undef, 64)
        FiniteFieldArithmetic.block_planes!(planes, buf, 1, Val(n))
        FiniteFieldArithmetic.block_from_planes!(out, 1, planes, Val(n))
        @test out == buf
    end
end

@testset "default_matmul_strategy across sizes, $P" for P in (
        conway_field(Val(1)), conway_field(Val(3)), conway_field(Val(8)), GF256_AES,
        conway_field(Val(16)), conway_field(Val(32)), conway_field(Val(64)),
        conway_field(Val(65)), GF2_128_GHASH)
    s = default_matmul_strategy(P)
    t = bitsliced_threshold(P)
    @test s isa BySizeMatMul && s.small === CLMulMatMul() &&
          s.large === BitslicedMatMul() && s.threshold == t
    # Check both small and large shapes against ScalarMatMul
    ref(A, B) = matmul!(ScalarMatMul(default_strategy(P)), similar(A, size(A, 1), size(B, 2)), A, B)
    for (m, p, q) in ((10, 12, 9), (64, 64, 64), (100, 100, 100))
        A, B = rand(rng, P, m, p), rand(rng, P, p, q)
        @test A * B == ref(A, B)
        x = rand(rng, P, p)
        @test A * x == vec(ref(A, reshape(x, p, 1)))
    end
end
