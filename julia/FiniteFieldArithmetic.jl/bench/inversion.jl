# J3: inversion strategies, direct division, and bulk inversion (Montgomery's trick) across
# nimber, polynomial-basis, and rank-encoded `Nim` fields. Recorded in src/inversion.md.
# Run: julia --project=julia/FiniteFieldArithmetic.jl/bench julia/FiniteFieldArithmetic.jl/bench/inversion.jl
# Optional filter argument: `inv`, `div`, `bulk`, `breakeven`, or `all` (default).
using FiniteFieldArithmetic, BenchmarkTools, Random
using FiniteFieldArithmetic: inverse, divide, Fermat, ItohTsujii, Euclid, LogTable,
    ScalarInv, MontgomeryInv, default_inv_strategy, default_bulkinv_strategy

const L = 4096

function inv_chain(s, x, y, n)          # latency: each inverse waits for the previous one
    for _ in 1:n
        x = inverse(s, x) + y
        iszero(x) && (x = y)
    end
    return x
end

function rand_nz(rng, ::Type{F}, n::Int) where {F}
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

function fast_ns(f, n::Int = L)
    f()
    t0 = time_ns(); f(); dt = time_ns() - t0
    reps = clamp(round(Int, 2.0e8 / max(dt, 1)), 5, 4000)
    best = typemax(UInt64)
    for _ in 1:reps
        t1 = time_ns(); f(); d = time_ns() - t1
        d < best && (best = d)
    end
    return round(best / n; digits = 1)
end

const INV_FIELDS = Any[("nimber GF(2^$(degree(F)))", F) for F in (GF256, GF2_16, GF2_32, GF2_64, GF2_128)]
append!(INV_FIELDS, [("Conway GF(2^$n)", conway_field(n)) for n in (8, 16, 17, 24, 32, 33, 48, 63, 64, 65, 80, 96, 127)])
append!(INV_FIELDS, [("AES GF(2^8)", GF256_AES), ("GHASH GF(2^128)", GF2_128_GHASH)])
append!(INV_FIELDS, [("Nim GF(2^$n)", nim_field(n)) for n in (12, 30, 60, 127)])

function run_inv()
    println("=== Scalar Inversion (ns/inv, throughput / latency over L=$L; Julia $VERSION, $(Sys.CPU_NAME)) ===")
    println(rpad("field", 22), rpad("default", 26), rpad("Fermat", 18), rpad("ItohTsujii", 18), "Euclid")
    for (name, F) in INV_FIELDS
        rng = Xoshiro(1)
        b = rand_nz(rng, F, L)
        c = similar(b)
        cells = String[]
        if F <: Nim
            t_sc = fast_ns(() -> batch_inv!(ScalarInv(), c, b))
            l_sc = fast_ns(() -> begin
                x, y = b[1], b[2]
                for _ in 1:L
                    x = inv(x) + y; iszero(x) && (x = y)
                end
                x
            end)
            push!(cells, "Nim $t_sc / $l_sc")
            for s in (Fermat(), ItohTsujii(), Euclid())
                t = fast_ns(() -> (c .= inverse.(Ref(s), b)))
                l = fast_ns(() -> inv_chain(s, b[1], b[2], L))
                push!(cells, "$t / $l")
            end
        else
            for s in (default_inv_strategy(F), Fermat(), ItohTsujii(), Euclid())
                t = fast_ns(() -> (c .= inverse.(Ref(s), b)))
                l = fast_ns(() -> inv_chain(s, b[1], b[2], L))
                push!(cells, "$t / $l")
            end
            cells[1] = string(nameof(typeof(default_inv_strategy(F))), " ", cells[1])
        end
        println(rpad(name, 22), rpad(cells[1], 26), rpad(cells[2], 18), rpad(cells[3], 18), cells[4])
    end
end

function run_div()
    println("\n=== Direct Division x / y (ns/div, throughput over L=$L) ===")
    println(rpad("field", 22), rpad("default /", 14), rpad("x * inv(y)", 14),
            rpad("x*Euclid(y)", 14), rpad("divide(Euc)", 14), "divide(Log)")
    div_fields = Any[("nimber GF(2^64)", GF2_64), ("nimber GF(2^128)", GF2_128),
                     ("Conway GF(2^8)", conway_field(8)), ("AES GF(2^8)", GF256_AES),
                     ("Conway GF(2^16)", conway_field(16)), ("Conway GF(2^17)", conway_field(17)),
                     ("Conway GF(2^32)", conway_field(32)), ("Conway GF(2^33)", conway_field(33)),
                     ("Conway GF(2^64)", conway_field(64)), ("Conway GF(2^65)", conway_field(65)),
                     ("Conway GF(2^127)", conway_field(127)), ("GHASH GF(2^128)", GF2_128_GHASH),
                     ("Nim GF(2^12)", nim_field(12)), ("Nim GF(2^30)", nim_field(30)),
                     ("Nim GF(2^60)", nim_field(60)), ("Nim GF(2^127)", nim_field(127))]
    for (name, F) in div_fields
        rng = Xoshiro(2)
        a = rand(rng, F, L)
        b = rand_nz(rng, F, L)
        c = similar(b)
        t_div = fast_ns(() -> (c .= a ./ b))
        t_xi  = fast_ns(() -> begin
            @inbounds for i in 1:L; c[i] = a[i] * inv(b[i]); end
        end)
        t_xe  = fast_ns(() -> begin
            @inbounds for i in 1:L; c[i] = a[i] * inverse(Euclid(), b[i]); end
        end)
        t_de  = fast_ns(() -> begin
            @inbounds for i in 1:L; c[i] = divide(Euclid(), a[i], b[i]); end
        end)
        t_dl  = (F <: PolyElement && degree(F) <= 16) ? string(fast_ns(() -> begin
            @inbounds for i in 1:L; c[i] = divide(LogTable(), a[i], b[i]); end
        end)) : "-"
        println(rpad(name, 22), rpad(t_div, 14), rpad(t_xi, 14),
                rpad(t_xe, 14), rpad(t_de, 14), t_dl)
    end
end

function run_bulk()
    println("\n=== Bulk Inversion: Montgomery's Trick (ns/elem over L=$L) ===")
    println(rpad("field", 22), rpad("default", 14), rpad("ScalarInv", 12),
            rpad("Mont (oop)", 12), rpad("Mont (inp)", 12), rpad("inv.(a)", 12), "speedup")
    bulk_fields = Any[("nimber GF(2^8)", GF256), ("nimber GF(2^16)", GF2_16),
                      ("nimber GF(2^32)", GF2_32), ("nimber GF(2^64)", GF2_64),
                      ("nimber GF(2^128)", GF2_128),
                      ("Conway GF(2^8)", conway_field(8)), ("Conway GF(2^16)", conway_field(16)),
                      ("Conway GF(2^17)", conway_field(17)), ("Conway GF(2^32)", conway_field(32)),
                      ("Conway GF(2^64)", conway_field(64)), ("Conway GF(2^65)", conway_field(65)),
                      ("Conway GF(2^127)", conway_field(127)), ("GHASH GF(2^128)", GF2_128_GHASH),
                      ("Nim GF(2^12)", nim_field(12)), ("Nim GF(2^17)", nim_field(17)),
                      ("Nim GF(2^30)", nim_field(30)), ("Nim GF(2^60)", nim_field(60)),
                      ("Nim GF(2^127)", nim_field(127))]
    for (name, F) in bulk_fields
        rng = Xoshiro(3)
        src = rand_nz(rng, F, L)
        dst = similar(src)
        a = copy(src)
        sdef = nameof(typeof(default_bulkinv_strategy(F)))
        t_sc = fast_ns(() -> batch_inv!(ScalarInv(), dst, src))
        t_mo = fast_ns(() -> batch_inv!(MontgomeryInv(), dst, src))
        t_mi = fast_ns(() -> batch_inv!(MontgomeryInv(), a))
        t_bc = fast_ns(() -> (dst .= inv.(src)))
        best = min(t_sc, t_mo)
        println(rpad(name, 22), rpad(string(sdef), 14), rpad(t_sc, 12),
                rpad(t_mo, 12), rpad(t_mi, 12), rpad(t_bc, 12),
                string(round(t_sc / t_bc; digits = 2), "x"))
    end
end

function run_breakeven()
    println("\n=== Bulk Inversion Break-even by Length k (ns total: ScalarInv / MontgomeryInv) ===")
    ks = (2, 3, 4, 6, 8, 12, 16, 32)
    print(rpad("field", 18))
    for k in ks
        print(rpad("k=$k", 12))
    end
    println()
    for (name, F) in [("GF2_64", GF2_64), ("GF2_128", GF2_128),
                      ("Conway 17", conway_field(17)), ("Conway 32", conway_field(32)),
                      ("Conway 64", conway_field(64)), ("Conway 65", conway_field(65)),
                      ("GHASH 128", GF2_128_GHASH),
                      ("Nim 17", nim_field(17)), ("Nim 60", nim_field(60)), ("Nim 127", nim_field(127))]
        rng = Xoshiro(4)
        print(rpad(name, 18))
        for k in ks
            src = rand_nz(rng, F, k)
            dst = similar(src)
            ts = round(Int, fast_ns(() -> batch_inv!(ScalarInv(), dst, src), 1))
            tm = round(Int, fast_ns(() -> batch_inv!(MontgomeryInv(1), dst, src), 1))
            print(rpad("$ts/$tm", 12))
        end
        println()
    end
end

mode = isempty(ARGS) ? "all" : ARGS[1]
mode in ("all", "inv") && run_inv()
mode in ("all", "div") && run_div()
mode in ("all", "bulk") && run_bulk()
mode in ("all", "breakeven") && run_breakeven()
