using Test, LinearAlgebra, FiniteFieldArithmetic
using FiniteFieldArithmetic: matmul!, CLMulMatMul, BitslicedMatMul, TableMatMul, mul_elementwise!

for n in (3, 13, 33, 126)
    F = nim_field(n)
    a, b = rand(F, 259), rand(F, 259)
    c = rand(F)
    ref = map(x -> x * c, a)
    @test MulBy(c).(a) == ref
    @test c .* a == a .* c == ref
    x, y = BitslicedVector(a), BitslicedVector(b)
    @test collect(x) == a
    @test x[end] == a[end]
    x[end] = a[end] = c
    @test Vector(x .+ y) == a .+ b
    @test Vector(x .* BitslicedVector([c])) == map(t -> t*c, a)
    @test Vector(mul_elementwise!(x, x, y)) == a .* b
    @test isempty(BitslicedVector(F[]) .* BitslicedVector(F[]))
    A = rand(F, 5, 7)
    for B in (rand(F, 7, 3), rand(F, 7))
        R = similar(B, 5, size(B)[2:end]...)
        for j in axes(B, 2), i in axes(A, 1)
            R[i,j] = sum(A[i,k]*B[k,j] for k in axes(A, 2))
        end
        @test A * B == R
        for s in (TableMatMul(), CLMulMatMul(), BitslicedMatMul())
            @test matmul!(s, similar(R), A, B) == R
        end
        @test mul!(copy(R), A, B, c, true) == c .* R .+ R
    end
end

@testset "constant broadcasts and strided products" begin
    F = nim_field(13)
    a, b = rand(F, 1025), rand(F, 1025)
    for c in (zero(F), one(F), rand(F))
        ref = map((x, y) -> c * (x + y), a, b)
        @test c .* (a .+ b) == (a .+ b) .* c == ref
    end
    A = view(rand(F, 10, 7), 1:2:10, :)
    B = rand(F, 7)
    C = view(zeros(F, 10), 2:2:10)
    @test mul!(C, A, B) == [sum(A[i,k]*B[k] for k in axes(A, 2)) for i in axes(A, 1)]
    @test zeros(F, 3, 0) * F[] == zeros(F, 3)
    @test_throws DimensionMismatch mul_elementwise!(BitslicedVector(a), BitslicedVector(b), BitslicedVector(B))
end
