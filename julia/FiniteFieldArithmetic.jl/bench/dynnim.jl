# J11: products, sums and inverses of DynNim{W} (ADR-0007) against the static Nim/Nimber types of
# the same degree, same-degree and mixed-degree (lcm), and above 128 with loaded data. Recorded in
# src/dynnim.md.
# Run: julia --project=julia/FiniteFieldArithmetic.jl/bench julia/FiniteFieldArithmetic.jl/bench/dynnim.jl [DATADIR]
# DATADIR holds nim_<L>.txt from research/dynamic_degree/rank_wide.jl (default: test/data, 130 and 135).
using FiniteFieldArithmetic, BenchmarkTools, Random

const K = 1024
function chain(x, y, n)
    for _ in 1:n
        x = x * y + y
    end
    return x
end
mixchain(xs, ys) = (acc = xs[1] * ys[1]; for i in 2:length(xs); acc += xs[i] * ys[i]; end; acc)
ns(t, k = K) = round(t / k * 1e9; digits = 1)
randrank(rng, d) = rand(rng, big(0):(big(2)^d - 1))

println("Julia ", VERSION, ", ", Sys.CPU_NAME)
println(rpad("case", 34), rpad("static", 10), rpad("DynNim", 10), "(ns per product, latency chain)")
for d in (3, 8, 12, 33, 64, 107, 127, 128)
    local rng = Xoshiro(d)
    F = nim_field(d)
    a, b = rand(rng, F), rand(rng, F)
    x, y = DynNim(a), DynNim(b)
    chain(x, y, 10)
    ts = @belapsed chain($a, $b, K)
    td = @belapsed chain($x, $y, K)
    println(rpad("same degree $d", 34), rpad(ns(ts), 10), ns(td))
end

# mixed degrees: a vector of elements of random degrees in 1:12, multiplied pairwise and summed;
# static: a Vector{Any} (what code mixing degrees gets today), DynNim: a Vector{DynNim{2}}
rng = Xoshiro(7)
degs = rand(rng, (1, 2, 3, 4, 6, 12), 2K)
stat = Any[nim_field(d)(rand(rng, UInt128) & ((UInt128(1) << d) - 1)) for d in degs]
dyn = [DynNim(s) for s in stat]
mixchain(dyn[1:K], dyn[(K + 1):end])
ts = @belapsed mixchain($(stat[1:K]), $(stat[(K + 1):end]))
td = @belapsed mixchain($(dyn[1:K]), $(dyn[(K + 1):end]))
println(rpad("mixed degrees | 12, product + sum", 34), rpad(ns(ts), 10), ns(td))

for (m, n) in ((3, 5), (7, 9), (24, 40), (63, 2))
    local rng = Xoshiro(m * n)
    a, b = rand(rng, nim_field(m)), rand(rng, nim_field(n))
    x, y = DynNim(a), DynNim(b)
    x * y
    local ts = @belapsed $a * $b
    local td = @belapsed $x * $y
    println(rpad("mixed $m × $n → $(lcm(m, n))", 34), rpad(round(ts * 1e9; digits = 1), 10), round(td * 1e9; digits = 1))
end

println()
println(rpad("inverse", 34), rpad("static", 10), "DynNim (ns)")
for d in (8, 12, 64, 127)
    local rng = Xoshiro(d)
    a = rand(rng, nim_field(d))
    iszero(a) && (a = one(a))
    x = DynNim(a)
    inv(x)
    println(rpad("degree $d", 34), rpad(round((@belapsed inv($a)) * 1e9; digits = 1), 10),
            round((@belapsed inv($x)) * 1e9; digits = 1))
end

println()
datadir = isempty(ARGS) ? joinpath(@__DIR__, "..", "test", "data") : ARGS[1]
println(rpad("above 128 (loaded data)", 34), rpad("W", 6), rpad("product", 10), rpad("inverse", 12), "first use (s)")
for f in sort(filter(f -> startswith(f, "nim_"), readdir(datadir)); by = f -> parse(Int, f[5:end-4]))
    L = parse(Int, f[5:end-4])
    W = cld(L, 64)
    T = DynNim{W}
    load_nim_degree!(T, joinpath(datadir, f))
    local rng = Xoshiro(L)
    x, y = T(L, randrank(rng, L)), T(L, randrank(rng, L))
    tf = @elapsed x * y                          # builds the tables of degree L
    tp = @belapsed $x * $y
    ti = @belapsed inv($x)
    println(rpad("degree $L", 34), rpad(W, 6), rpad(round(tp * 1e9; digits = 1), 10),
            rpad(round(ti * 1e6; digits = 1), 12), round(tf; digits = 2), "   (product ns, inverse µs)")
end
