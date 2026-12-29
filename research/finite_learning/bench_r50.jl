include("r50_experiment.jl")
seed_filter = isempty(ARGS) ? nothing : parse(Int,only(ARGS))
isnothing(seed_filter) || seed_filter in 4601:4610 || error("unknown seed")
println("eighths,n,seed,r49,r50,pairs49,pairs50,retargets49,retargets50,full,total49,total50")
for row in readlines(joinpath(@__DIR__,"results","r49.csv"))[2:end]
    k,n,seed,_,base,targets,pairs,_,total = parse.(Int,split(row,','))
    isnothing(seed_filter) || seed==seed_filter || continue
    a = teacher45(Xoshiro(seed),n,k)
    rng = Xoshiro(seed+10000)
    rand(rng,E24[2:end],n,24)
    calls = Ref(0)
    r = learn50(x->(calls[]+=1; eval26(a,x)),n,rng)
    @assert canonical26(a)==canonical26(r.tree) && r.calls==calls[]
    println(join((k,n,seed,base,r.calls,pairs,r.pair_calls,targets,r.retargets,
                  r.full,total,total-base+r.calls),','))
    flush(stdout)
end
