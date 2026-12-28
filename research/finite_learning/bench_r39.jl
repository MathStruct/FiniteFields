include("r39_experiment.jl")

function run39()
    println("shape,n,seed,start,bases,skipped,discovery,certificate,fallback,calls,seconds,exact")
    for n in (32,64,128,256,512), shape in (:random,:comb), seed in 2901:2910, start in (3,2)
        a = teacher29(Xoshiro(seed),n,shape;nonzero=true)
        trial() = learn39(x->eval26(a,x),n,Xoshiro(seed+10000),start)
        warm = trial()
        t = @timed trial()
        r = t.value
        @assert isequal(warm,r) && t.compile_time==0
        exact = canonical26(a)==canonical26(r.tree)
        @assert exact && (r.fallback>0 || r.certificate==3n-2)
        println(join((shape,n,seed,start,r.bases,r.skipped,r.discovery,r.certificate,r.fallback,r.calls,t.time,exact),','))
        flush(stdout)
    end
end
run39()
