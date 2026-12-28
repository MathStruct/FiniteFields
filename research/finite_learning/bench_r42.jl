include("r42_experiment.jl")
println("shape,n,seed,floor,retries,discovery,certificate,fallback,calls,exact")
for line in readlines(joinpath(@__DIR__,"results","r37.csv"))[2:end]
    row = split(line,',')
    shape,n,seed = Symbol(row[1]),parse(Int,row[2]),parse(Int,row[3])
    a = teacher29(Xoshiro(seed),n,shape;nonzero=true)
    for floor in 3:5
        r = learn42(x->eval26(a,x),n,Xoshiro(seed+10000),floor)
        exact = canonical26(a)==canonical26(r.tree)
        @assert exact && (r.fallback>0 || r.certificate==3n-2)
        @assert floor!=3 || r.calls==parse(Int,row[9])
        println(join((shape,n,seed,floor,r.retries,r.discovery,r.certificate,r.fallback,r.calls,exact),','))
    end
end
