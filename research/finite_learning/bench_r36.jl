include("r36_experiment.jl")

function run36()
    println("shape,n,seed,discovery,certificate,fallback,calls,seconds,exact")
    for n in (32,64,128,256,512), shape in (:random,:comb), seed in 2901:2910
        a = teacher29(Xoshiro(seed),n,shape;nonzero=true)
        trial() = learn36(x->eval26(a,x),n,Xoshiro(seed+10000))
        warm = trial()
        t = @timed trial()
        r = t.value
        @assert isequal(warm,r) && t.compile_time==0
        exact = canonical26(a)==canonical26(r.tree)
        @assert exact && (r.fallback>0 || r.certificate==3n-2)
        println(join((shape,n,seed,r.discovery,r.certificate,r.fallback,r.calls,t.time,exact),','))
        flush(stdout)
    end
end
run36()
