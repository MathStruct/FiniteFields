include("r45_experiment.jl")
println("eighths,n,seed,selected,three,five,calls,retries,certificate,fallback,exact")
for eighths in (0,1,2,4,6,8), n in (32,64,128,256,512), seed in 4601:4610
    a = teacher45(Xoshiro(seed),n,eighths)
    f = x->eval26(a,x)
    b,c = (learn42(f,n,Xoshiro(seed+10000),p) for p in (3,5))
    r = learn44(f,n,Xoshiro(seed+10000))
    exact = all(t->canonical26(t.tree)==canonical26(a),(b,c,r))
    @assert exact && r.calls==(r.selected==5 ? c.calls : b.calls)
    println(join((eighths,n,seed,r.selected,b.calls,c.calls,r.calls,r.retries,r.certificate,r.fallback,exact),','))
end
