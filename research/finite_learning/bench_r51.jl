include("r51_experiment.jl")
seed_filter = isempty(ARGS) ? nothing : parse(Int,only(ARGS))
isnothing(seed_filter) || seed_filter in 4601:4610 || error("unknown seed")
println("eighths,n,seed,r50,r51,pairs50,pairs51,retargets50,retargets51,attempts,two,full,total50,total51")
for row in readlines(joinpath(@__DIR__,"results","r50.csv"))[2:end]
    k,n,seed,_,base,_,pairs,_,targets,_,_,total = parse.(Int,split(row,','))
    isnothing(seed_filter) || seed==seed_filter || continue
    a = teacher45(Xoshiro(seed),n,k)
    rng = Xoshiro(seed+10000)
    rand(rng,E24[2:end],n,24)
    calls = Ref(0)
    r = learn51(x->(calls[]+=1; eval26(a,x)),n,rng)
    @assert canonical26(a)==canonical26(r.tree) && r.calls==calls[]
    println(join((k,n,seed,base,r.calls,pairs,r.pair_calls,targets,r.retargets,
                  r.attempts,r.two,r.full,total,total-base+r.calls),','))
    flush(stdout)
end
