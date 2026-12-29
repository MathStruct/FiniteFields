include("r49_experiment.jl")
println("eighths,n,seed,r33,r49,retargets,pair_calls,total46,total49")
for row in readlines(joinpath(@__DIR__,"results","r46.csv"))[2:end]
    k,n,seed,_,_,d,c,f,total = parse.(Int,split(row,',')[1:9])
    f>0 || continue
    isempty(ARGS) || seed==parse(Int,only(ARGS)) || continue
    a = teacher45(Xoshiro(seed),n,k)
    rng = Xoshiro(seed+10000)
    rand(rng,E24[2:end],n,24) # R46 extensions draw from a separate stream.
    ref = copy(rng)
    oracle = x->eval26(a,x)
    b = learn33(oracle,n,ref)
    r = learn49(oracle,n,rng)
    @assert b.calls==f && r.calls<=f && d+c+f==total
    @assert (r.retargets,r.pair_calls)==(b.retargets,b.pair_calls)
    @assert rand(rng,UInt64)==rand(ref,UInt64)
    @assert canonical26(a)==canonical26(r.tree)==canonical26(b.tree)
    println(join((k,n,seed,f,r.calls,r.retargets,r.pair_calls,total,d+c+r.calls),','))
    flush(stdout)
end
