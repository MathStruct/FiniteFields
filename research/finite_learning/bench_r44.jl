include("r44_experiment.jl")
println("shape,n,seed,selected,three,five,calls,retries,certificate,fallback,exact")
for firstseed in (2901,4301,4401), shape in (:random,:comb), n in (32,64,128,256,512), seed in firstseed:firstseed+9
    a = teacher29(Xoshiro(seed),n,shape;nonzero=true)
    f = x->eval26(a,x)
    b,c = (learn42(f,n,Xoshiro(seed+10000),p) for p in (3,5))
    r = learn44(f,n,Xoshiro(seed+10000))
    exact = all(t->canonical26(t.tree)==canonical26(a),(b,c,r))
    @assert exact && r.calls==(r.selected==5 ? c.calls : b.calls)
    println(join((shape,n,seed,r.selected,b.calls,c.calls,r.calls,r.retries,r.certificate,r.fallback,exact),','))
end
