using FiniteFieldArithmetic, BenchmarkTools, Random, Profile

function scan_degree(f, a)
    for x in a
        Base.donotdelete(f(x))
    end
end

println(VERSION, " ", Sys.CPU_NAME)
for n in (12, 126), f in (minimal_degree, hash)
    a = rand(Xoshiro(3), nim_field(n), 4096)
    t = @benchmark scan_degree($f, $a) seconds=1
    println(n, " ", f, " ns/element ", minimum(t).time / length(a),
            " allocations/scan ", minimum(t).allocs)
    Profile.clear()
    @profile for _ in 1:500
        scan_degree(f, a)
    end
    Profile.print(format=:flat, sortedby=:count, mincount=3, C=false)
end
