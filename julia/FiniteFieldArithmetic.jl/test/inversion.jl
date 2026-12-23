# J3: inversion strategies Fermat(), ItohTsujii(), Euclid(), direct division `divide(s, x, y)`,
# and bulk inversion (Montgomery's trick: `batch_inv`, `batch_inv!`, `inv.(a)`), for nimbers,
# polynomial-basis fields and rank-encoded `Nim` fields.
#
# Oracle: x · y = 1 with the field's own product (tested against independent references in
# nimber*.jl, conway.jl and nimfield.jl), and agreement with the reference inverse of each
# representation (`Recursive` for nimbers, Fermat's x^(2^n - 2) by square-and-multiply on BigInt
# polynomials for polynomial bases, as in test/conway.jl).

using FiniteFieldArithmetic
using FiniteFieldArithmetic: bits, inverse, divide, Recursive, MulTable, LogTable, LogTable16,
    CLMul, Fermat, ItohTsujii, Euclid, InvStrategy, MulStrategy, BulkInvStrategy,
    ScalarInv, MontgomeryInv, default_inv_strategy, default_bulkinv_strategy,
    euclid_inv_bits, euclid_div_bits, PCLMUL, field_modulus
using Random, Test

const INV_STRATEGIES = (Fermat(), ItohTsujii(), Euclid())
const NIMBER_LEVELS = (GF2, GF4, GF16, GF256, GF2_16, GF2_32, GF2_64, GF2_128)
const POLY_FIELDS = Any[conway_field(n) for n in (1, 2, 3, 4, 7, 8, 13, 16, 17, 31, 32, 33, 63, 64, 65, 92, 127)]
append!(POLY_FIELDS, [poly_field(1, 0x00), GF256_AES, GF2_128_GHASH, pseudo_conway_field(128)])
const NIM_FIELDS = Any[nim_field(n) for n in (3, 12, 17, 30, 60, 127)]

# BigInt reference for polynomial bases: x^(2^n - 2) mod f.
function ref_inv_poly(x::F) where {F}
    n = degree(F)
    f = (big(1) << n) | big(field_modulus(F))
    deg(a) = iszero(a) ? -1 : ndigits(a; base = 2) - 1
    pmod(c) = (while deg(c) >= n; c = xor(c, f << (deg(c) - n)); end; c)
    function mulmod(u, v)             # (names distinct from the outer locals: a closure
        acc = big(0)                  # assigning `r` would share the outer `r`)
        while !iszero(v)
            isodd(v) && (acc = xor(acc, u))
            u, v = u << 1, v >> 1
        end
        return pmod(acc)
    end
    r, a, e = big(1), big(bits(x)), big(2)^n - 2
    while e > 0
        isodd(e) && (r = mulmod(r, a))
        a = mulmod(a, a)
        e >>= 1
    end
    return r
end

inv_samples(F, rng) = degree(F) <= 10 ? [x for x in elements(F) if !iszero(x)] :
    [x for x in vcat(rand(rng, F, 400), [one(F), F(max_bits_of(F))]) if !iszero(x)]
max_bits_of(F) = (big(1) << degree(F)) - 1

function rand_nonzero(rng, ::Type{F}, n::Int) where {F}
    out = Vector{F}(undef, n)
    for i in 1:n
        x = rand(rng, F)
        while iszero(x)
            x = rand(rng, F)
        end
        out[i] = x
    end
    return out
end

# 0-based offset-indexed vector for testing non-1-based axes in mont_chunked! and inv.
struct ZeroBasedVec{T} <: AbstractVector{T}
    data::Vector{T}
end
Base.axes(v::ZeroBasedVec) = (0:(length(v.data) - 1),)
Base.size(v::ZeroBasedVec) = (length(v.data),)
Base.getindex(v::ZeroBasedVec, i::Int) = v.data[i + 1]
Base.setindex!(v::ZeroBasedVec, val, i::Int) = (v.data[i + 1] = val; v)
Base.similar(v::ZeroBasedVec, ::Type{S}, dims::Tuple{UnitRange{Int}}) where {S} =
    ZeroBasedVec(Vector{S}(undef, length(dims[1])))

@testset "strategies on nimber fields" begin
    rng = Xoshiro(31)
    for F in NIMBER_LEVELS, s in INV_STRATEGIES
        @testset "$F, $s" begin
            for x in inv_samples(F, rng)
                y = inverse(s, x)
                @test y isa F
                @test y == inverse(Recursive(), x)
            end
            @test_throws DivideError inverse(s, zero(F))
        end
    end
    # all of GF(2^16)
    for s in INV_STRATEGIES
        @test all(inverse(s, x) == inverse(Recursive(), x) for x in elements(GF2_16) if !iszero(x))
    end
end

@testset "strategies on polynomial-basis fields" begin
    rng = Xoshiro(32)
    for F in POLY_FIELDS, s in INV_STRATEGIES
        @testset "$F, $s" begin
            xs = inv_samples(F, rng)
            for x in xs
                y = inverse(s, x)
                @test y isa F
                @test isone(x * y)
            end
            for x in Iterators.take(xs, 60)
                @test big(bits(inverse(s, x))) == ref_inv_poly(x)
            end
            @test_throws DivideError inverse(s, zero(F))
        end
    end
    # all of GF(2^16), Conway
    C = conway_field(16)
    for s in INV_STRATEGIES
        @test all(isone(x * inverse(s, x)) for x in elements(C) if !iszero(x))
    end
end

@testset "strategies on Nim fields" begin
    rng = Xoshiro(320)
    for F in NIM_FIELDS, s in INV_STRATEGIES
        @testset "$F, $s" begin
            for x in inv_samples(F, rng)
                y = inverse(s, x)
                @test y isa F
                @test isone(x * y)
                @test y == inv(x)
            end
            @test_throws DivideError inverse(s, zero(F))
        end
    end
end

@testset "adversarial Euclid inputs and reducible moduli" begin
    for F in POLY_FIELDS
        N = degree(F)
        T = FiniteFieldArithmetic.storagetype(F)
        low = field_modulus(F)
        corners = F[one(F), F(max_bits_of(F))]
        # Powers of x: exercises maximum trailing zeros and shifts
        for k in 0:(N - 1)
            push!(corners, FiniteFieldArithmetic.unsafe_frombits(F, one(T) << k))
        end
        # (f ⊻ 1) >> 1: after step 0, u == 1 while v has degree N - 1 (tests UInt128 phase exit!)
        if N >= 2
            top_half = ((low ⊻ one(T)) >> 1) | (one(T) << (N - 1))
            push!(corners, FiniteFieldArithmetic.unsafe_frombits(F, top_half))
        end
        # Near the 64-bit boundary for UInt128 fields
        if N >= 65
            for d in (62, 63, 64, min(65, N - 1))
                push!(corners, FiniteFieldArithmetic.unsafe_frombits(F, (one(T) << d) | one(T)))
                push!(corners, FiniteFieldArithmetic.unsafe_frombits(F, (one(T) << d)))
            end
        end
        for y in corners
            iszero(y) && continue
            iy = inverse(Euclid(), y)
            @test isone(y * iy)
            @test iy == inverse(ItohTsujii(), y)
            for x in (zero(F), one(F), y, F(max_bits_of(F)))
                q = divide(Euclid(), x, y)
                @test q * y == x
                @test q == x * iy
            end
        end
    end
    # Reducible moduli must throw ArgumentError (both even and odd constant term)
    @test_throws ArgumentError euclid_inv_bits(UInt8(0x03), Val(8), UInt8(0x01))     # x^8 + 1 = (x+1)^8, gcd with x+1 is x+1
    @test_throws ArgumentError euclid_inv_bits(UInt64(0x03), Val(64), UInt64(0x01))  # x^64 + 1, gcd with x+1
    @test_throws ArgumentError euclid_inv_bits(UInt128(0x03), Val(128), UInt128(0x01))
    @test_throws ArgumentError euclid_inv_bits(UInt128(0x07), Val(65), UInt128(0x03))# x^65+x+1 = (x^2+x+1)*...
    # Direct division on reducible moduli (including even constant term x | f at N > 64)
    @test_throws ArgumentError euclid_div_bits(UInt8(0x05), UInt8(0x03), Val(8), UInt8(0x01))
    @test_throws ArgumentError euclid_div_bits(UInt64(0x05), UInt64(0x03), Val(64), UInt64(0x01))
    @test_throws ArgumentError euclid_div_bits(UInt128(0x05), UInt128(0x03), Val(128), UInt128(0x01))
    @test_throws ArgumentError euclid_div_bits(UInt128(0x05), UInt128(0x02), Val(128), UInt128(0x00))
end

@testset "direct division: divide(s, x, y) and /" begin
    rng = Xoshiro(34)
    for F in vcat(collect(NIMBER_LEVELS), POLY_FIELDS, NIM_FIELDS)
        strats = Any[Fermat(), ItohTsujii(), Euclid()]
        if F <: PolyElement
            degree(F) <= 8 && push!(strats, MulTable())
            degree(F) <= 16 && push!(strats, LogTable())
        end
        @testset "$F" begin
            ys = inv_samples(F, rng)
            xs = degree(F) <= 6 ? collect(elements(F)) : vcat([zero(F), one(F), F(max_bits_of(F))], rand(rng, F, 30))
            for s in strats
                for (x, y) in zip(Iterators.cycle(xs), Iterators.take(ys, max(length(xs), 40)))
                    q = divide(s, x, y)
                    @test q isa F
                    @test q * y == x
                    @test q == x * inverse(s, y)
                end
                y1 = first(ys)
                @test divide(s, zero(F), y1) == zero(F)
                @test divide(s, y1, one(F)) == y1
                @test divide(s, y1, y1) == one(F)
                @test_throws DivideError divide(s, one(F), zero(F))
                @test_throws DivideError divide(s, zero(F), zero(F))
                @test (@inferred divide(s, y1, y1)) isa F
            end
            # Default `/`
            for (x, y) in zip(Iterators.cycle(xs), Iterators.take(ys, 40))
                @test x / y == x * inv(y)
                @test (x / y) * y == x
            end
            @test zero(F) / one(F) == zero(F)
            @test_throws DivideError one(F) / zero(F)
            @test_throws DivideError zero(F) / zero(F)
            @test (@inferred one(F) / one(F)) isa F
        end
    end
    # Exhaustive check of direct Euclid and LogTable division on GF(256) polynomial fields
    for F in (conway_field(8), GF256_AES)
        els = collect(elements(F))
        @test all(divide(Euclid(), x, y) * y == x for x in els for y in els if !iszero(y))
        @test all(divide(LogTable(), x, y) * y == x for x in els for y in els if !iszero(y))
        @test all((x / y) * y == x for x in els for y in els if !iszero(y))
    end
    # Conway GF(2^16): direct LogTable division on all denominators
    C16 = conway_field(16)
    a16 = C16(0x1234)
    @test all(divide(LogTable(), a16, y) * y == a16 for y in elements(C16) if !iszero(y))
    @test all((a16 / y) * y == a16 for y in elements(C16) if !iszero(y))
end

@testset "inv and / use default_inv_strategy" begin
    rng = Xoshiro(33)
    for F in vcat(collect(NIMBER_LEVELS), POLY_FIELDS)
        s = default_inv_strategy(F)
        @test s isa Union{InvStrategy, MulStrategy}
        x, y = rand(rng, F), rand(rng, F)
        iszero(x) && (x = one(F))
        @test inv(x) == inverse(s, x)
        @test y / x == y * inverse(s, x)
        @test_throws DivideError inv(zero(F))
        @test (@inferred inv(x)) isa F
        for s2 in INV_STRATEGIES
            @test (@inferred inverse(s2, x)) isa F
        end
    end
end

@testset "bulk inversion (Montgomery's trick)" begin
    rng = Xoshiro(35)
    test_fields = Any[GF2, GF4, GF256, GF2_16, GF2_32, GF2_64, GF2_128,
                      poly_field(1, 0x00), conway_field(8), GF256_AES, conway_field(16),
                      conway_field(17), conway_field(32), conway_field(33), conway_field(64),
                      conway_field(65), conway_field(127), GF2_128_GHASH, pseudo_conway_field(128),
                      nim_field(3), nim_field(12), nim_field(17), nim_field(30),
                      nim_field(60), nim_field(127)]
    lengths = (0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 15, 16, 17, 255, 256, 257, 259, 513)

    for F in test_fields
        @testset "$F" begin
            @test default_bulkinv_strategy(F) isa BulkInvStrategy
            for len in lengths
                src = rand_nonzero(rng, F, len)
                ref = F[inv(x) for x in src]
                for s in (ScalarInv(), MontgomeryInv(), default_bulkinv_strategy(F))
                    dst = similar(src)
                    out = batch_inv!(s, dst, src)
                    @test out === dst
                    @test dst == ref
                end
                @test batch_inv(src) == ref
                # In-place batch_inv!(a) and batch_inv!(a, a)
                a1 = copy(src)
                @test batch_inv!(a1) === a1
                @test a1 == ref
                a2 = copy(src)
                @test batch_inv!(MontgomeryInv(), a2, a2) === a2
                @test a2 == ref
                # Standalone inv.(src) and dst .= inv.(src)
                @test inv.(src) == ref
                dst2 = similar(src)
                dst2 .= inv.(src)
                @test dst2 == ref
                a3 = copy(src)
                a3 .= inv.(a3)
                @test a3 == ref
            end

            # Zero element throws DivideError at sampled positions (including around block boundary 256)
            for (len, zpos) in ((1, 1), (2, 1), (2, 2), (10, 5), (10, 10),
                                (300, 1), (300, 255), (300, 256), (300, 257), (300, 270), (300, 300))
                src = rand_nonzero(rng, F, len)
                src[zpos] = zero(F)
                dst = similar(src)
                @test_throws DivideError batch_inv!(MontgomeryInv(), dst, src)
                @test_throws DivideError batch_inv!(ScalarInv(), dst, src)
                @test_throws DivideError batch_inv(src)
                @test_throws DivideError inv.(src)
            end

            # DimensionMismatch
            @test_throws DimensionMismatch batch_inv!(Vector{F}(undef, 4), rand_nonzero(rng, F, 5))
            @test_throws DimensionMismatch batch_inv!(MontgomeryInv(), Matrix{F}(undef, 2, 3), Matrix{F}(undef, 3, 2))
        end
    end

    # Aliasing, overlapping views, non-IndexLinear arrays, 2D arrays, broadcast fusion
    @testset "aliasing, views, shapes, and broadcast fusion" begin
        for F in (GF2_64, GF2_128, conway_field(32), conway_field(64), GF2_128_GHASH, nim_field(60))
            buf = rand_nonzero(rng, F, 600)
            # Forward, backward, and reversed overlapping views under ScalarInv, MontgomeryInv,
            # default dispatch, below-threshold lengths (2, 3), and `.= inv.(...)`
            for F_ov in (F,)
                for (n_ov, s_list) in ((2, (ScalarInv(), MontgomeryInv(4), default_bulkinv_strategy(F_ov))),
                                       (3, (ScalarInv(), MontgomeryInv(4), default_bulkinv_strategy(F_ov))),
                                       (500, (ScalarInv(), MontgomeryInv(), default_bulkinv_strategy(F_ov))))
                    for s_ov in s_list
                        b1 = copy(buf)
                        ref1 = F_ov[inv(x) for x in view(buf, 1:n_ov)]
                        batch_inv!(s_ov, view(b1, 2:(n_ov + 1)), view(b1, 1:n_ov))
                        @test view(b1, 2:(n_ov + 1)) == ref1
                        b2 = copy(buf)
                        ref2 = F_ov[inv(x) for x in view(buf, 2:(n_ov + 1))]
                        batch_inv!(s_ov, view(b2, 1:n_ov), view(b2, 2:(n_ov + 1)))
                        @test view(b2, 1:n_ov) == ref2
                        b3 = copy(buf)
                        batch_inv!(s_ov, view(b3, n_ov:-1:1), view(b3, 1:n_ov))
                        @test view(b3, n_ov:-1:1) == ref1
                    end
                    # Overlapping broadcast assignment `.= inv.(...)`
                    b4 = copy(buf)
                    ref4 = F_ov[inv(x) for x in view(buf, 1:n_ov)]
                    view(b4, 2:(n_ov + 1)) .= inv.(view(b4, 1:n_ov))
                    @test view(b4, 2:(n_ov + 1)) == ref4
                end
            end
            # Strided view (non-unit step)
            sv = view(buf, 1:2:599)
            sd = similar(collect(sv))
            batch_inv!(MontgomeryInv(), sd, sv)
            @test sd == F[inv(x) for x in sv]
            # 2D Matrix and Transpose (non-IndexLinear)
            M = reshape(rand_nonzero(rng, F, 17 * 19), 17, 19)
            @test batch_inv(M) == reshape(F[inv(x) for x in M], 17, 19)
            MT = transpose(M)
            dstT = similar(M, size(MT))
            batch_inv!(MontgomeryInv(), dstT, MT)
            @test dstT == F[inv(MT[i, j]) for i in axes(MT, 1), j in axes(MT, 2)]
            # Broadcast shape expansion & heterogeneous dest eltype
            col = reshape(rand_nonzero(rng, F, 10), 10, 1)
            mat = Matrix{F}(undef, 10, 4)
            mat .= inv.(col)
            @test all(mat[i, j] == inv(col[i, 1]) for i in 1:10, j in 1:4)
            anydst = Vector{Any}(undef, 10)
            anydst .= inv.(vec(col))
            @test anydst == Any[inv(x) for x in vec(col)]
            # Fused broadcasts: a .+ inv.(b), c .* inv.(b), c .* a .+ inv.(b)
            a = rand_nonzero(rng, F, 600)
            b = rand_nonzero(rng, F, 600)
            c = rand_nonzero(rng, F, 1)[1]
            out = similar(a)
            out .= a .+ inv.(b)
            @test out == F[a[i] + inv(b[i]) for i in eachindex(a)]
            out .= c .* inv.(b)
            @test out == F[c * inv(b[i]) for i in eachindex(b)]
            out .= c .* a .+ inv.(b)
            @test out == F[c * a[i] + inv(b[i]) for i in eachindex(a)]
            out .= inv.(b) .+ c .* a
            @test out == F[inv(b[i]) + c * a[i] for i in eachindex(a)]
            # Zero allocations for out-of-place PolyElement batch_inv!
            if F <: PolyElement
                dst_p = similar(a)
                alloc_poly = let dst_p = dst_p, a = a
                    batch_inv!(MontgomeryInv(), dst_p, a)
                    @allocated batch_inv!(MontgomeryInv(), dst_p, a)
                end
                @test alloc_poly == 0
            end
            # Zero allocations for fused broadcast out .= a .+ inv.(b)
            alloc_fused = let out = out, a = a, b = b
                f_fused!(o, x, y) = (o .= x .+ inv.(y))
                f_fused!(out, a, b)
                @allocated f_fused!(out, a, b)
            end
            @test alloc_fused == 0
        end

        # Also test overlapping views on ScalarInv-default small fields (e.g. GF256, Conway 8)
        for F in (GF256, GF2_16, conway_field(8))
            a = F[2, 4, 5, 7]
            ref = F[inv(x) for x in a[1:3]]
            b1 = copy(a); batch_inv!(view(b1, 2:4), view(b1, 1:3)); @test b1[2:4] == ref
            b2 = copy(a); view(b2, 2:4) .= inv.(view(b2, 1:3)); @test b2[2:4] == ref
        end

        # Repeated-index in-place views (dst === src, yet distinct indices alias the same slot)
        for F in (GF256, GF2_64, conway_field(64), nim_field(60))
            for n in (3, 257)
                raw = rand_nonzero(rng, F, n)
                idx = vcat(collect(1:(n - 1)), 1)
                expected = F[inv(raw[i]) for i in idx]
                for s_rep in (ScalarInv(), MontgomeryInv(10), MontgomeryInv(), default_bulkinv_strategy(F))
                    v = view(copy(raw), idx)
                    batch_inv!(s_rep, v)
                    @test v == expected
                end
                v_bc = view(copy(raw), idx)
                v_bc .= inv.(v_bc)
                @test v_bc == expected
            end
        end

        # Abstract and union element types (regression: must not throw MethodError)
        abs_v = BinaryFieldElement[GF256(2), GF2_64(3), conway_field(32)(5), nim_field(30)(7)]
        abs_ref = BinaryFieldElement[inv(x) for x in abs_v]
        @test inv.(abs_v) == abs_ref
        abs_dst = similar(abs_v); abs_dst .= inv.(abs_v); @test abs_dst == abs_ref
        @test batch_inv(abs_v) == abs_ref
        abs_m = copy(abs_v); batch_inv!(MontgomeryInv(), abs_m); @test abs_m == abs_ref

        u_v = Union{GF2_64, GF2_128}[GF2_64(2), GF2_128(4), GF2_64(2), GF2_64(5)]
        u_ref = Union{GF2_64, GF2_128}[inv(x) for x in u_v]
        @test inv.(u_v) == u_ref
        u_inp = copy(u_v); u_inp .= inv.(u_inp); @test u_inp == u_ref
        u_m = copy(u_v); batch_inv!(MontgomeryInv(), u_m); @test u_m == u_ref

        # Zero-dimensional broadcast must unwrap to scalar (matching Base DefaultArrayStyle{0})
        for F in (GF256, GF2_64, GF2_128, conway_field(64), GF2_128_GHASH, nim_field(60))
            z0 = fill(F(2))
            r0 = inv.(z0)
            @test r0 isa F
            @test r0 == inv(F(2))
            z0_dst = fill(F(1))
            z0_dst .= inv.(z0)
            @test z0_dst[] == inv(F(2))
        end

        # 0-based offset-indexed vector (tests non-1-based axes in mont_chunked! and inv.)
        for F in (GF2_64, conway_field(64), nim_field(60))
            raw = rand_nonzero(rng, F, 300)
            ov = ZeroBasedVec(copy(raw))
            od = ZeroBasedVec(similar(raw))
            batch_inv!(MontgomeryInv(), od, ov)
            @test od.data == F[inv(x) for x in raw]
            ov_inp = ZeroBasedVec(copy(raw))
            batch_inv!(MontgomeryInv(), ov_inp)
            @test ov_inp.data == F[inv(x) for x in raw]
            ov_bc = inv.(ov)
            @test ov_bc isa ZeroBasedVec && ov_bc.data == F[inv(x) for x in raw]
        end
    end
end

@testset "software fallback without PCLMULQDQ" begin
    rng = Xoshiro(36)
    saved = PCLMUL[]
    try
        PCLMUL[] = false
        for F in (GF2_64, GF2_128, conway_field(32), conway_field(64), GF2_128_GHASH, nim_field(60))
            xs = rand_nonzero(rng, F, 40)
            ys = rand_nonzero(rng, F, 40)
            for (x, y) in zip(xs, ys)
                @test divide(Euclid(), x, y) * y == x
                @test (x / y) * y == x
            end
            dst = similar(xs)
            batch_inv!(MontgomeryInv(), dst, xs)
            @test all(isone(xs[i] * dst[i]) for i in eachindex(xs))
            @test inv.(xs) == dst
        end
    finally
        PCLMUL[] = saved
    end
end
