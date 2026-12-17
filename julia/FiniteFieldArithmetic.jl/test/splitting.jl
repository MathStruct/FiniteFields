# J14: subfield splittings F = E ⊕ E⊥ for E = F_{2^d} ⊂ F = F_{2^n}, and the transverse gate
# σ_trans(x_E + x_⊥) = x_E + σ̃(x_⊥).
#
# Oracles, independent of the implementation:
# - E = {x : x^(2^d) = x}, by repeated squaring with the field's own `*` (Lidl–Niederreiter,
#   Finite Fields, 2nd ed., Thm. 2.3 with its proof, cited from memory; mathlib
#   FiniteField.roots_X_pow_card_sub_X);
# - Tr_{F/E}(x) = Σ_{i < n/d} x^(2^(d i)), by repeated squaring;
# - the coordinate complement: the pivots of the reduced echelon form of E (pivot = highest set
#   bit) are exactly the highest set bits of the nonzero elements of E, enumerated for n ≤ 12.

using FiniteFieldArithmetic
using FiniteFieldArithmetic: bits, storagetype, unsafe_frombits
using Random, Test

sp_sq(x, s) = (for _ in 1:s; x = x * x; end; x)
sp_trace(x, d) = sum(sp_sq(x, d * i) for i in 0:(degree(typeof(x)) ÷ d - 1))
sp_in_E(x, d) = sp_sq(x, d) == x
sp_top(b) = 8 * sizeof(b) - 1 - leading_zeros(b)
sp_unit(F, i) = unsafe_frombits(F, one(storagetype(F)) << i)
sp_samples(F, rng, m) = degree(F) <= 12 ? collect(elements(F)) :
    vcat([zero(F), one(F)], [rand(rng, F) for _ in 1:m])
sp_divisors(n) = [d for d in 1:n if n % d == 0]

function sp_rank(vs)
    rows = UInt128[]
    for v in vs
        r = UInt128(v)
        for p in rows
            r = min(r, r ⊻ p)
        end
        iszero(r) || push!(rows, r)
        sort!(rows; rev = true)
    end
    return length(rows)
end

# x_⊥ from its transverse coordinates
sp_lift(S, F, c) = sum((isodd(c >> (i - 1)) ? b : zero(F) for (i, b) in enumerate(splitting_bases(S)[2]));
                       init = zero(F))

# the third derivative of g at x in directions a, b, c (zero for every quadratic map)
sp_d3(g, x, a, b, c) = g(x) + g(x + a) + g(x + b) + g(x + c) + g(x + a + b) + g(x + a + c) +
                       g(x + b + c) + g(x + a + b + c)
sp_d2(g, x, a, b) = g(x) + g(x + a) + g(x + b) + g(x + a + b)

function check_splitting(F, d, kind; rng = Xoshiro(14), m = 60)
    n = degree(F)
    S = SubfieldSplitting(F, d; kind)
    T = storagetype(F)
    @test S isa SubfieldSplitting{F, T}
    autokind = isodd(n ÷ d) ? :trace : :coordinate
    @test S.kind === (kind === :auto ? autokind : kind)
    BE, BP = splitting_bases(S)
    @test BE isa Vector{F} && BP isa Vector{F}
    @test length(BE) == d && length(BP) == n - d
    @test sp_rank(bits.(vcat(BE, BP))) == n                         # a basis of F
    @test all(b -> sp_in_E(b, d), BE)                                 # dim d inside E: spans E
    if S.kind === :coordinate
        @test all(b -> count_ones(bits(b)) == 1, BP)                  # unit vectors
        if n <= 12                                                     # pivots = top bits of E
            P = Set(sp_top(bits(e)) for e in elements(F) if !iszero(e) && sp_in_E(e, d))
            @test length(P) == d
            @test Set(sp_top(bits(b)) for b in BP) == setdiff(Set(0:(n - 1)), P)
        end
    else
        @test isodd(n ÷ d)
        @test all(b -> iszero(sp_trace(b, d)), BP)                    # E⊥ = ker Tr_{F/E}
    end
    xs = sp_samples(F, rng, m)
    w(x) = transverse_weight(S, x)
    for x in xs
        xE, xP = split_subfield(S, x)
        @test xE isa F && xP isa F
        @test xE + xP == x
        @test sp_in_E(xE, d)
        @test split_subfield(S, xE) == (xE, zero(F))
        @test split_subfield(S, xP) == (zero(F), xP)
        S.kind === :trace && @test xE == sp_trace(x, d)              # Tr(x_E) = (n/d) x_E = x_E
        c = transverse_coordinates(S, x)
        @test c isa T
        @test c >> (n - d) == 0
        @test sp_lift(S, F, c) == xP
        @test w(x) == count_ones(c)
        @test (w(x) == 0) == sp_in_E(x, d)
        S.kind === :coordinate && @test w(x) == count_ones(bits(xP))
        # the gate: fixes x_E, contracts the transverse weight by at least one
        y = transverse_gate(S, x)
        @test y isa F
        @test split_subfield(S, y)[1] == xE
        @test w(y) <= max(w(x) - 1, 0)
        @test transverse_coordinates(S, y) == c & (c >> 1)           # σ̃(c)_i = c_i c_{i+1}
        z = x
        for _ in 1:w(x)
            z = transverse_gate(S, z)
        end
        @test z == xE                                                 # reaches E in w(x) steps
        @test transverse_gate(S, xE) == xE                            # fixes E pointwise
        @test transverse_gate(S, x, identity) == x
        @test transverse_gate(S, x, c -> zero(c)) == xE
        @test transverse_gate(S, x, c -> ~c) == xE + sp_lift(S, F, ~c & ((one(T) << (n - d)) - one(T)))
    end
    for _ in 1:20
        x, y = rand(rng, F), rand(rng, F)
        @test split_subfield(S, x + y) == split_subfield(S, x) .+ split_subfield(S, y)
        @test transverse_coordinates(S, x + y) == transverse_coordinates(S, x) ⊻ transverse_coordinates(S, y)
        a, b, c = rand(rng, F), rand(rng, F), rand(rng, F)
        @test iszero(sp_d3(v -> transverse_gate(S, v), x, a, b, c))    # quadratic over F_2
    end
    if n - d >= 2                                                      # and not affine
        u, v = BP[1], BP[2]
        @test !iszero(sp_d2(v -> transverse_gate(S, v), zero(F), u, v))
    end
    return S
end

check_splittings(F; kw...) = for d in sp_divisors(degree(F))
    check_splitting(F, d, :auto; kw...)
    isodd(degree(F) ÷ d) && d < degree(F) && check_splitting(F, d, :coordinate; kw...)
end

@testset "nimber levels: the upper bits" begin
    for F in (GF2, GF4, GF16, GF256, GF2_16, GF2_32, GF2_64, GF2_128)
        check_splittings(F)
        n = degree(F)
        for d in sp_divisors(n)
            S = SubfieldSplitting(F, d)
            @test splitting_bases(S)[1] == [sp_unit(F, i) for i in 0:(d - 1)]
            @test splitting_bases(S)[2] == [sp_unit(F, i) for i in d:(n - 1)]
            ispow2(d) || continue
            j = trailing_zeros(d)
            for x in sp_samples(F, Xoshiro(2), 50)
                lo = d == 8 * sizeof(storagetype(F)) ? bits(x) : bits(x) & ((one(storagetype(F)) << d) - one(storagetype(F)))
                @test split_subfield(S, x) == (unsafe_frombits(F, lo), unsafe_frombits(F, bits(x) ⊻ lo))
                @test (transverse_weight(S, x) == 0) == (level_distance(x, j) == 0)
            end
        end
    end
end

@testset "rank-encoded, Conway, pseudo-Conway, AES, GHASH" begin
    for n in (3, 5, 6, 10, 12, 24, 30, 127)
        check_splittings(nim_field(n); m = 30)
    end
    for n in (4, 6, 8, 12, 15, 20, 64)
        check_splittings(conway_field(n); m = 30)
    end
    for n in first(pseudo_conway_degrees(), 2)
        check_splittings(pseudo_conway_field(n); m = 10)
    end
    check_splittings(GF256_AES)
    check_splittings(GF2_128_GHASH; m = 20)
end

@testset "the documented non-canonical case: GF(2^6) ⊃ GF(2^3), rank encoding" begin
    F = nim_field(6)
    S = SubfieldSplitting(F, 3)
    @test S.kind === :coordinate
    # ι(GF(2^3)) = span{0x01, 0x1c, 0x28} (the rank basis of GF(2^3) through DynNim); pivots 0, 4, 5
    @test splitting_bases(S)[1] == F.([0x01, 0x1c, 0x28])
    @test splitting_bases(S)[2] == F.([0x02, 0x04, 0x08])
    # n/d = 2: Tr_{F/E} vanishes on E, so ker Tr is no complement
    @test_throws ArgumentError SubfieldSplitting(F, 3; kind = :trace)
    # n/d = 3: the trace kernel
    @test SubfieldSplitting(F, 2).kind === :trace
end

@testset "subfield through embed and DynNim" begin
    rng = Xoshiro(7)
    for (E, F) in ((GF16, GF2_64), (nim_field(3), nim_field(12)), (conway_field(4), conway_field(12)),
                   (GF4, nim_field(6)))
        S = SubfieldSplitting(F, degree(E))
        for _ in 1:30
            e = embed(F, rand(rng, E))
            @test split_subfield(S, e) == (e, zero(F))
            @test transverse_gate(S, e) == e
        end
    end
    # the rank basis of GF(2^d) carried into GF(2^n) by DynNim spans E
    for (d, n) in ((3, 6), (2, 6), (4, 12), (3, 12), (6, 12), (5, 10))
        F = nim_field(n)
        S = SubfieldSplitting(F, d)
        imgs = [F(embed_degree(DynNim(d, UInt128(1) << t), n).r[1]) for t in 0:(d - 1)]
        @test all(e -> split_subfield(S, e) == (e, zero(F)), imgs)
    end
end

@testset "arguments" begin
    @test_throws ArgumentError SubfieldSplitting(GF256, 3)            # 3 ∤ 8
    @test_throws ArgumentError SubfieldSplitting(GF256, 0)
    @test_throws ArgumentError SubfieldSplitting(GF256, 4; kind = :trace)
    @test_throws ArgumentError SubfieldSplitting(GF256, 4; kind = :other)
    @test SubfieldSplitting(GF256, 8).kind === :trace                  # E = F, E⊥ = 0
    S = SubfieldSplitting(GF256, 8)
    @test splitting_bases(S)[2] == GF256[]
    @test transverse_gate(S, GF256(0x53)) == GF256(0x53)
    @test occursin("GF(2^8)", sprint(show, SubfieldSplitting(GF256, 4)))
end

@testset "E-module and Galois structure of the complement" begin
    # (is E⊥ closed under multiplication by E, under σ^d, under σ)
    function structure(F, d; kind = :auto)
        S = SubfieldSplitting(F, d; kind)
        BE, BP = splitting_bases(S)
        inP(x) = iszero(split_subfield(S, x)[1])
        return (all(inP(e * b) for e in BE, b in BP), all(inP(frobenius(b, d)) for b in BP),
                all(inP(frobenius(b)) for b in BP))
    end
    # the trace kernel: an E-subspace, stable under the whole Galois group
    for (F, d) in ((nim_field(6), 2), (nim_field(12), 4), (nim_field(10), 2), (conway_field(6), 2),
                   (conway_field(15), 5), (nim_field(30), 10))
        @test structure(F, d) == (true, true, true)
    end
    # nimber upper bits: an E-subspace, but σ^d moves it
    for (F, d) in ((GF16, 2), (GF256, 4), (GF256, 2), (GF2_64, 16))
        @test structure(F, d) == (true, false, false)
    end
    # coordinate complements outside the nimbers: here neither
    for (F, d, kind) in ((nim_field(6), 3, :auto), (nim_field(12), 3, :auto), (conway_field(6), 3, :auto),
                         (conway_field(15), 5, :coordinate))
        @test structure(F, d; kind) == (false, false, false)
    end
end
