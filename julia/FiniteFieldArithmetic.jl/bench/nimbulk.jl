using FiniteFieldArithmetic, BenchmarkTools, Profile
using FiniteFieldArithmetic: matmul!, ScalarMatMul, CLMul, mul_elementwise!
function measure(F)
    a, b, c = rand(F, 4096), rand(F, 4096), rand(F)
    x, y = BitslicedVector(a), BitslicedVector(b)
    z = similar(x)
    A = rand(F, 64, 64)
    C = similar(A)
    println(F)
    @btime map(t -> t * $c, $a)
    @btime $c .* $a
    @btime $a .* $b
    @btime mul_elementwise!($z, $x, $y)
    @btime matmul!(ScalarMatMul(CLMul()), $C, $A, $A)
    @btime $A * $A
    Profile.clear()
    @profile for _ in 1:500
        mul_elementwise!(z, x, y)
    end
    Profile.print(format=:flat, sortedby=:count, mincount=3)
end
BenchmarkTools.DEFAULT_PARAMETERS.seconds = 0.3
measure(nim_field(13))
measure(nim_field(65))

using FiniteFieldArithmetic: const_mul_broadcasted, LazyMulBy, ScalarConstMul
function compare_constants(F, n)
    c, a = rand(F), rand(F, n)
    println(F, " length ", n)
    for s in (ScalarConstMul(), LazyMulBy(1))
        @btime Base.materialize(const_mul_broadcasted($s, $c, $a))
    end
end
for n in (3, 7, 13, 31, 63, 65, 126), len in (256, 512, 1024)
    compare_constants(nim_field(n), len)
end
