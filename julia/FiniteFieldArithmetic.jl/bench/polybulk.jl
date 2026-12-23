# Benchmarks for PolyElement bulk operations (backlog J1a, src/polyfield.md):
#   julia --project=bench bench/polybulk.jl constmul [quick]
#   julia --project=bench bench/polybulk.jl matmul [quick]
#   julia --project=bench bench/polybulk.jl matvec [quick]
#
# Measures:
# 1. `constmul`: ScalarConstMul vs LazyMulBy(0) vs LazyMulBy(typemax(Int)) across degrees and
#    lengths, to set `default_constmul_strategy` and `mulby_threshold` for PolyElement.
# 2. `matmul`: ScalarMatMul(default_strategy), TableMatMul, CLMulMatMul (transposed & columns),
#    and BitslicedMatMul across degrees and square sizes, to set `default_matmul_strategy` and
#    `bitsliced_threshold` for PolyElement.
# 3. `matvec`: CLMulMatMul transposed vs columns on few columns (q = 1, 2, 4, 8) and various
#    sizes of A, to set `clmul_by_columns` for PolyElement.

using BenchmarkTools, Random
using FiniteFieldArithmetic
using FiniteFieldArithmetic: default_strategy, has_pclmul, ScalarConstMul, LazyMulBy,
    const_mul_broadcasted, ScalarMatMul, TableMatMul, CLMulMatMul, BitslicedMatMul, matmul_add!,
    clmul_transposed_add!, clmul_columns_add!
using Base.Broadcast: broadcasted, materialize, materialize!

const MODE = isempty(ARGS) ? "all" : ARGS[1]
const QUICK = "quick" in ARGS

const BENCH_FIELDS = (
    ("Conway 2^1", conway_field(Val(1))),
    ("Conway 2^3", conway_field(Val(3))),
    ("Conway 2^8", conway_field(Val(8))),
    ("AES 2^8", GF256_AES),
    ("Conway 2^12", conway_field(Val(12))),
    ("Conway 2^16", conway_field(Val(16))),
    ("Conway 2^24", conway_field(Val(24))),
    ("Conway 2^32", conway_field(Val(32))),
    ("Conway 2^48", conway_field(Val(48))),
    ("Conway 2^64", conway_field(Val(64))),
    ("Conway 2^65", conway_field(Val(65))),
    ("Conway 2^96", conway_field(Val(96))),
    ("GHASH 2^128", GF2_128_GHASH),
)

e_new(s, c, a) = materialize(const_mul_broadcasted(s, c, a))
e_into(s, out, c, a) = materialize!(out, const_mul_broadcasted(s, c, a))
e_fused(s, out, c, a, b) = materialize!(out, broadcasted(+, const_mul_broadcasted(s, c, a), b))

function run_constmul()
    lengths = QUICK ? (32, 128, 512, 4096, 16384) :
              (16, 32, 64, 96, 128, 192, 256, 384, 512, 768, 1024, 4096, 16384)
    strats = (("C", ScalarConstMul()), ("B", LazyMulBy(0)), ("B0", LazyMulBy(typemax(Int))))
    exprs = ("new", "into", "fused")
    secs = QUICK ? 0.05 : 0.15
    println("=== ConstMul (median ns/element) ===")
    for (name, F) in BENCH_FIELDS
        println("\n", name, " (N=", degree(F), ", bytes=", cld(degree(F), 8), ")")
        println(rpad("n", 7), join((rpad(sn * " " * e, 13) for (sn, _) in strats for e in exprs)))
        res = Dict{Tuple{String, Int}, Dict{String, Float64}}()
        for n in lengths
            rng = Xoshiro(n)
            a, b, out, c = rand(rng, F, n), rand(rng, F, n), Vector{F}(undef, n), rand(rng, F)
            line = rpad(string(n), 7)
            for (sn, s) in strats
                d = res[(sn, n)] = Dict{String, Float64}()
                for (en, bm) in (("new", @benchmarkable e_new($s, $c, $a) seconds = secs),
                                 ("into", @benchmarkable e_into($s, $out, $c, $a) seconds = secs),
                                 ("fused", @benchmarkable e_fused($s, $out, $c, $a, $b) seconds = secs))
                    tune!(bm)
                    t = median(run(bm)).time / n
                    d[en] = t
                    line *= rpad(string(round(t; digits = 3)), 13)
                end
            end
            println(line)
            flush(stdout)
        end
        wins(n) = all(res[("B", n)][e] < res[("C", n)][e] for e in exprs)
        be = findfirst(i -> all(wins, lengths[i:end]), eachindex(lengths))
        println("B beats C in every expression from n = ",
                be === nothing ? "never" : lengths[be])
    end
end

function ns_mm(f!, F, m, p, q)
    rng = Xoshiro(m + 7p + 13q)
    A = rand(rng, F, m, p)
    B = q == 1 ? rand(rng, F, p) : rand(rng, F, p, q)
    C = q == 1 ? zeros(F, m) : zeros(F, m, q)
    f!(C, A, B)                                          # compile, warm caches on initialized C
    t = @belapsed $f!(fill!($C, zero($F)), $A, $B) samples = 5 evals = 1 seconds = 2
    return t * 1e9 / (m * p * q)
end

function run_matmul()
    grid = QUICK ? (32, 64, 128, 256) : (16, 24, 32, 48, 64, 96, 128, 192, 256, 384, 512)
    pcl = has_pclmul()
    println("=== MatMul square n×n×n (min ns/muladd; PCLMULQDQ=", pcl, ") ===")
    r(x) = lpad(round(x; sigdigits = 3), 8)
    for (name, F) in BENCH_FIELDS
        println("\n", name, " (N=", degree(F), ")")
        println(rpad("n", 6), lpad("Scalar", 8), lpad("Table", 8), lpad("CL-tr", 8),
                lpad("CL-col", 8), lpad("Bitsl", 8))
        for n in grid
            t_sc = n <= 128 ? ns_mm((C, A, B) -> matmul_add!(ScalarMatMul(default_strategy(F)), C, A, B), F, n, n, n) : NaN
            t_tb = n <= 128 ? ns_mm((C, A, B) -> matmul_add!(TableMatMul(), C, A, B), F, n, n, n) : NaN
            t_ct = pcl ? ns_mm(clmul_transposed_add!, F, n, n, n) : NaN
            t_cc = pcl ? ns_mm(clmul_columns_add!, F, n, n, n) : NaN
            t_bs = ns_mm((C, A, B) -> matmul_add!(BitslicedMatMul(), C, A, B), F, n, n, n)
            println(rpad(string(n), 6), isnan(t_sc) ? lpad("-", 8) : r(t_sc),
                    isnan(t_tb) ? lpad("-", 8) : r(t_tb), isnan(t_ct) ? lpad("-", 8) : r(t_ct),
                    isnan(t_cc) ? lpad("-", 8) : r(t_cc), r(t_bs))
            flush(stdout)
        end
    end
end

function run_matvec()
    if !has_pclmul()
        println("=== MatVec skipped: PCLMULQDQ unavailable ===")
        return nothing
    end
    shapes = QUICK ? ((128, 128), (512, 512), (1024, 1024)) :
             ((64, 64), (128, 128), (256, 256), (512, 512), (1024, 1024), (2048, 2048),
              (16, 4096), (4096, 16))
    qs = (1, 2, 4, 8, 16)
    fields = (
        ("Conway 2^8", conway_field(Val(8))),
        ("Conway 2^16", conway_field(Val(16))),
        ("Conway 2^32", conway_field(Val(32))),
        ("Conway 2^64", conway_field(Val(64))),
        ("GHASH 2^128", GF2_128_GHASH),
    )
    println("=== MatVec CLMulMatMul transposed vs columns (min ns/muladd) ===")
    r(x) = lpad(round(x; sigdigits = 3), 8)
    for (name, F) in fields
        println("\n", name)
        for (m, p) in shapes, q in qs
            kib = m * p * sizeof(F) ÷ 1024
            tt = ns_mm(clmul_transposed_add!, F, m, p, q)
            tc = ns_mm(clmul_columns_add!, F, m, p, q)
            println(rpad("$m × $p × $q", 18), lpad("A $(kib) KiB", 13),
                    "  tr", r(tt), "  col", r(tc), "  tr/col ", lpad(round(tt / tc; digits = 2), 5))
            flush(stdout)
        end
    end
end

println("Julia ", VERSION, ", ", Sys.CPU_NAME, ", ", Sys.CPU_THREADS, " threads")
(MODE == "all" || MODE == "constmul") && run_constmul()
(MODE == "all" || MODE == "matmul") && run_matmul()
(MODE == "all" || MODE == "matvec") && run_matvec()
