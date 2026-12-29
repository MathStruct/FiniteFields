include("r53_experiment.jl")
seed_filter = isempty(ARGS) ? nothing : parse(Int,only(ARGS))
isnothing(seed_filter) || seed_filter in 4601:4610 || error("unknown seed")
println("eighths,n,seed,four,sixteen,r53,pairs,retargets,full,changed,tries,hits,total")
rows = readlines(joinpath(@__DIR__,"results","r52.csv"))[2:end]
for idx in 2:3:length(rows)
    k,n,seed,cap,four,_,_,_,total = parse.(Int,split(rows[idx],',')[1:9])
    isnothing(seed_filter) || seed_filter==seed || continue
    partner = parse.(Int,split(rows[idx+1],',')[1:5])
    @assert cap==4 && partner[1:4]==[k,n,seed,16]
    a = teacher45(Xoshiro(seed),n,k)
    rng = Xoshiro(seed+10000)
    rand(rng,E24[2:end],n,24)
    calls = Ref(0)
    r = learn53(x->(calls[]+=1; eval26(a,x)),n,rng)
    @assert canonical26(a)==canonical26(r.tree) && r.calls==calls[]
    println(join((k,n,seed,four,partner[5],r.calls,r.pair_calls,r.retargets,r.full,
                  r.changed,join(r.tries,':'),join(r.hits,':'),total-four+r.calls),','))
    flush(stdout)
end
