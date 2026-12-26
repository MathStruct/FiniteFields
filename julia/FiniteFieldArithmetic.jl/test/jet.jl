# JET.jl: no possible errors found by abstract interpretation in the package, and no runtime
# dispatch in the arithmetic hot paths. (DispatchDoctor's `@stable` in the source additionally
# throws on any type-unstable call to an arithmetic method; the test suite exercises them all.)
using FiniteFieldArithmetic
using FiniteFieldArithmetic: mul, inverse, Recursive, MulTable, LogTable, LogTable16, CLMul,
    ScalarMatMul, TableMatMul, CLMulMatMul, BitslicedMatMul, BySizeMatMul, matmul!,
    default_matmul_strategy, mul_elementwise!, ScalarConstMul,
    LazyMulBy, const_mul_broadcasted
using JET, Test

@testset "JET" begin
    JET.test_package(FiniteFieldArithmetic; target_modules = (FiniteFieldArithmetic,))
    a, b = GF256(0x53), GF256(0xca)
    for s in (Recursive(), MulTable(), LogTable(), LogTable16(), CLMul())
        @test_opt mul(s, a, b)
        @test_opt inverse(s, a)
    end
    @test_opt a + b
    @test_opt a * b
    @test_opt a / b
    @test_opt a^7
    @test_opt GF16(3) * GF256(5)
    for F in (GF2_16, GF2_32, GF2_64, GF2_128)
        x, y = F(0x53), F(0xca)
        for s in (Recursive(), MulTable(), LogTable(), LogTable16(), CLMul())
            @test_opt mul(s, x, y)
            @test_opt inverse(s, x)
        end
        @test_opt x^7
        @test_opt minimal_level(x)                     # J9 (reduce_field is unstable by design)
        @test_opt minimal_degree(x)
        @test_opt inv(x)
        @test_opt x / y
    end
    # polynomial-basis fields (J1a)
    for F in (conway_field(Val(3)), conway_field(Val(8)), conway_field(Val(64)),
              conway_field(Val(127)), GF256_AES, GF2_128_GHASH)
        x, y = F(5), F(3)
        @test_opt x * y
        @test_opt inv(x)
        @test_opt x / y
        @test_opt x^7
    end
    @test_opt conway_field(Val(8))
    # table strategies for small polynomial-basis fields (J1a)
    for F in (conway_field(Val(4)), conway_field(Val(8)), GF256_AES, conway_field(Val(13)),
              conway_field(Val(16)))
        x, y = F(5), F(3)
        @test_opt mul(LogTable(), x, y)
        @test_opt inverse(LogTable(), x)
        if degree(F) <= 8
            @test_opt mul(MulTable(), x, y)
            @test_opt inverse(MulTable(), x)
        end
    end
    # rank-encoded fields (J10)
    for F in (nim_field(Val(3)), nim_field(Val(12)), nim_field(Val(107)), nim_field(Val(127)))
        x, y = F(5), F(3)
        @test_opt x * y
        @test_opt inv(x)
        @test_opt x / y
        @test_opt minimal_degree(x)
    end
    @test_opt embed(nim_field(Val(12)), nim_field(Val(3))(5))
    # Conway fields ↔ rank-encoded fields (J10)
    @test_opt embed(nim_field(Val(12)), conway_field(Val(3))(5))
    @test_opt embed(nim_field(Val(24)), conway_field(Val(8))(5))
    @test_opt embed(nim_field(Val(126)), conway_field(Val(21))(5))
    @test_opt embed(conway_field(Val(12)), nim_field(Val(3))(5))
    @test_opt embed(conway_field(Val(24)), GF256(5))
    F = nim_field(Val(13))
    A = rand(F, 3, 3)
    v = BitslicedVector(vec(A))
    @test_opt MulBy(A[1])(A[2])
    @test_opt matmul!(CLMulMatMul(), similar(A), A, A)
    @test_opt mul_elementwise!(similar(v), v, v)
    # pseudo-Conway fields (J1a)
    for n in (93, 122, 128)
        P = pseudo_conway_field(Val(n))
        @test_opt P(5) * P(3)
        @test_opt inv(P(5))
        @test_opt embed(nim_field(Val(n)), P(5))
        @test_opt embed(P, nim_field(Val(n))(5))
    end
    @test_opt embed(pseudo_conway_field(Val(124)), conway_field(Val(62))(5))
    # dynamic degrees (J11): one concrete type, so mixed degrees are type-stable
    # (the one-time preparation of a width, degree or pair runs through `invokelatest`)
    for W in (2, 3)
        x, y = DynNim{W}(12, 5), DynNim{W}(9, 3)
        @test_opt x * y
        @test_opt x + y
        @test_opt inv(x)
        @test_opt x / y
        @test_opt x^7
        @test_opt minimal_degree(x)
        @test_opt reduce_degree(x)
    end
    # trace and norm (J12)
    for (E, F) in ((GF16, GF256), (GF4, GF2_128), (nim_field(Val(3)), nim_field(Val(12))),
                   (GF16, nim_field(Val(12))), (conway_field(Val(4)), conway_field(Val(12))),
                   (GF2, GF256_AES), (GF2_128_GHASH, GF2_128_GHASH))
        x = F(5)
        @test_opt field_trace(x)
        @test_opt field_norm(x)
        @test_opt field_trace(E, x)
        @test_opt field_norm(E, x)
    end
    for W in (2, 3)
        x = DynNim{W}(12, 5)
        @test_opt field_trace(x, 4)
        @test_opt field_norm(x, 4)
    end
    # Frobenius and subfield distances (J13)
    for F in (GF2, GF256, GF2_128, nim_field(Val(12)), conway_field(Val(12)), GF256_AES,
              GF2_128_GHASH)
        x = F(1)
        @test_opt frobenius(x)
        @test_opt frobenius(x, 3)
        @test_opt frobenius_syndrome(x, 2)
        @test_opt syndrome_weight(x, 2)
    end
    @test_opt level_distance(GF2_64(5), 3)
    for W in (2, 3)
        x = DynNim{W}(12, 5)
        @test_opt frobenius(x, 5)
        @test_opt frobenius_syndrome(x, 4)
        @test_opt syndrome_weight(x, 4)
    end
    # subfield splittings and the transverse gate (J14)
    for (F, d) in ((GF2, 1), (GF256, 4), (GF2_128, 32), (nim_field(Val(6)), 3), (nim_field(Val(12)), 4),
                   (conway_field(Val(12)), 6), (GF256_AES, 2), (GF2_128_GHASH, 64))
        S = SubfieldSplitting(F, d)
        x = F(1)
        @test_opt split_subfield(S, x)
        @test_opt transverse_coordinates(S, x)
        @test_opt transverse_weight(S, x)
        @test_opt transverse_gate(S, x)
        @test_opt transverse_gate(S, x, identity)
    end
    # algebraic normal form and degree (J15)
    for T in (UInt8, UInt16, UInt128)
        @test_opt anf!(zeros(T, 16))
        @test_opt algebraic_degrees(zeros(T, 16), 3)
    end
    @test_opt anf(x -> x * x * x, GF256)
    @test_opt algebraic_degree(x -> x * x * x, nim_field(Val(6)))
    @test_opt algebraic_degrees(x -> field_trace(x), GF16)
    # univariate polynomials (J16)
    for F in (GF2, GF256, GF2_128, nim_field(Val(12)), conway_field(Val(13)), GF256_AES)
        p, q = FieldPoly(F[1, 1, 0, 1]), FieldPoly(F[1, 1])     # 0/1: valid in GF2 too
        x = F(1)
        @test_opt p + q
        @test_opt p * q
        @test_opt x * p
        @test_opt p(x)
        @test_opt divrem(p, q)
        @test_opt rem(p, q)
        @test_opt gcd(p, q)
        @test_opt gcdx(p, q)
        @test_opt monic(p)
        @test_opt powermod(p, 5, q)
        @test_opt p^3
    end
    @test_opt FieldPoly(GF16[1, 2])(GF256(3))                # evaluation in an extension
    # inversion strategies, direct division, and bulk inversion (J3)
    for F in (GF256, GF2_16, GF2_64, GF2_128, conway_field(Val(8)), conway_field(Val(16)),
              conway_field(Val(32)), conway_field(Val(64)), conway_field(Val(127)),
              GF2_128_GHASH, nim_field(Val(12)), nim_field(Val(60)), nim_field(Val(127)))
        x, y = F(5), F(3)
        for s in (FiniteFieldArithmetic.Fermat(), FiniteFieldArithmetic.ItohTsujii(),
                  FiniteFieldArithmetic.Euclid())
            @test_opt inverse(s, x)
            @test_opt FiniteFieldArithmetic.divide(s, x, y)
        end
        if F <: PolyElement && degree(F) <= 16
            @test_opt FiniteFieldArithmetic.divide(LogTable(), x, y)
        end
        @test_opt inv(x)
        @test_opt x / y
        a, dst = fill(x, 20), fill(x, 20)
        @test_opt batch_inv(a)
        @test_opt batch_inv!(dst, a)
        @test_opt batch_inv!(a)
        @test_opt batch_inv!(FiniteFieldArithmetic.MontgomeryInv(), dst, a)
        @test_opt batch_inv!(FiniteFieldArithmetic.ScalarInv(), dst, a)
        @test_opt Base.Broadcast.materialize(Base.Broadcast.broadcasted(inv, a))
        @test_opt Base.Broadcast.materialize!(dst, Base.Broadcast.broadcasted(inv, a))
        @test_opt Base.Broadcast.materialize!(dst, Base.Broadcast.broadcasted(+, a, Base.Broadcast.broadcasted(inv, a)))
        @test_opt Base.Broadcast.materialize!(dst, Base.Broadcast.broadcasted(*, x, Base.Broadcast.broadcasted(inv, a)))
    end
    # bulk operations (J8)
    for F in (GF256, GF2_16, GF2_32, GF2_64, GF2_128)
        x = F(0x53)
        A, B, C = fill(x, 3, 3), fill(x, 3, 3), fill(x, 3, 3)
        m = MulBy(x)
        @test_opt m(x)
        for s in (ScalarMatMul(MulTable()), TableMatMul(), CLMulMatMul(), BitslicedMatMul(),
                  default_matmul_strategy(F), BySizeMatMul(TableMatMul(), BitslicedMatMul(), 2))
            @test_opt matmul!(s, C, A, B)
        end
        @test_opt A * B
        v, w = fill(x, 3), fill(x, 3)
        @test_opt matmul!(CLMulMatMul(), w, A, v)                # matrix × vector (FF-P2)
        @test_opt A * v
        # constant times array (J8c)
        a = fill(x, 70)
        for s in (ScalarConstMul(), LazyMulBy(0), LazyMulBy(typemax(Int)))
            @test_opt const_mul_broadcasted(s, x, a)
            @test_opt Base.Broadcast.materialize(const_mul_broadcasted(s, x, a))
        end
        @test_opt m(GF2(1))                                       # fallback for other operands
        @test_opt Base.Broadcast.materialize!(similar(a),
            Base.Broadcast.broadcasted(+, const_mul_broadcasted(LazyMulBy(50), x, a), a))
        @test_opt x * a                                # Base broadcasts: the same hook as x .* a
    end
    for F in (GF256, GF2_16, GF2_32, GF2_64, GF2_128)
        v = BitslicedVector(fill(F(3), 70))
        @test_opt mul_elementwise!(v, v, v)
    end
    # bulk operations for polynomial-basis fields (J1a)
    for P in (conway_field(Val(1)), conway_field(Val(3)), conway_field(Val(8)), GF256_AES,
              conway_field(Val(12)), conway_field(Val(17)), conway_field(Val(32)),
              conway_field(Val(64)), conway_field(Val(65)), conway_field(Val(69)), GF2_128_GHASH)
        x = one(P)
        A, B, C = fill(x, 3, 3), fill(x, 3, 3), fill(x, 3, 3)
        @test_opt MulBy(x)
        m = MulBy(x)
        @test_opt m(x)
        rm = FiniteFieldArithmetic.RightMulBy(m)
        @test_opt rm(x)
        @test_opt m(FieldPoly(P[x]))                   # mixed-operand fallback (left & right)
        @test_opt rm(FieldPoly(P[x]))
        for s in (ScalarMatMul(FiniteFieldArithmetic.default_strategy(P)), TableMatMul(),
                  CLMulMatMul(), BitslicedMatMul(), default_matmul_strategy(P),
                  BySizeMatMul(CLMulMatMul(), BitslicedMatMul(), 2))
            @test_opt matmul!(s, C, A, B)
        end
        @test_opt A * B
        @test_opt FiniteFieldArithmetic.LinearAlgebra.mul!(C, A, B, true, false)
        @test_opt FiniteFieldArithmetic.LinearAlgebra.mul!(C, A, B, x, x)
        @test_opt FiniteFieldArithmetic.LinearAlgebra.mul!(C, A, B, true, x)
        v, w = fill(x, 3), fill(x, 3)
        @test_opt matmul!(CLMulMatMul(), w, A, v)
        @test_opt matmul!(BitslicedMatMul(), w, A, v)
        @test_opt A * v
        @test_opt FiniteFieldArithmetic.LinearAlgebra.mul!(w, A, v, x, true)
        @test_opt matmul!(CLMulMatMul(), view(C, 1:2:3, :), view(A, 1:2:3, :), B)
        a = fill(x, 70)
        for s in (ScalarConstMul(), LazyMulBy(0), LazyMulBy(typemax(Int)))
            @test_opt const_mul_broadcasted(s, x, a)
            @test_opt const_mul_broadcasted(s, a, x)
            @test_opt Base.Broadcast.materialize(const_mul_broadcasted(s, x, a))
            @test_opt Base.Broadcast.materialize(const_mul_broadcasted(s, a, x))
        end
        @test_opt Base.Broadcast.materialize!(similar(a),
            Base.Broadcast.broadcasted(+, const_mul_broadcasted(LazyMulBy(50), x, a), a))
        @test_opt x * a
    end
end
