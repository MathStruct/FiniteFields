include("r52_experiment.jl")
function run52(row,cap)
    k,n,seed,_,base,_,pairs,_,targets,attempts,two,full,_,total = parse.(Int,split(row,','))
    a = teacher45(Xoshiro(seed),n,k)
    rng = Xoshiro(seed+10000)
    rand(rng,E24[2:end],n,24)
    calls = Ref(0)
    seconds = @elapsed r = learn52(x->(calls[]+=1; eval26(a,x)),n,rng,cap)
    @assert canonical26(a)==canonical26(r.tree) && r.calls==calls[]
    if cap==1
        @assert (base,pairs,targets,attempts,two,full)==
                (r.calls,r.pair_calls,r.retargets,only(r.tries),only(r.hits),r.full)
    end
    join((k,n,seed,cap,r.calls,r.pair_calls,r.retargets,r.full,total-base+r.calls,
          join(r.tries,':'),join(r.hits,':')),','),seconds
end

rows = readlines(joinpath(@__DIR__,"results","r51.csv"))[2:end]
if ARGS==["time"]
    sample = filter(row->split(row,',')[2]=="512",rows)[1:3]
    run52(first(sample),16)
    println("eighths,n,seed,cap,seconds")
    for (i,row) in enumerate(sample), cap in circshift([1,4,16],1-i)
        _,seconds = run52(row,cap)
        println(join(split(row,',')[1:3],','),",",cap,",",seconds)
    end
else
    seed = isempty(ARGS) ? nothing : parse(Int,only(ARGS))
    isnothing(seed) || seed in 4601:4610 || error("unknown seed")
    println("eighths,n,seed,cap,calls,pairs,retargets,full,total,tries,hits")
    for row in rows, cap in (1,4,16)
        isnothing(seed) || parse(Int,split(row,',')[3])==seed || continue
        println(first(run52(row,cap)))
        flush(stdout)
    end
end
