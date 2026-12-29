include("r54_experiment.jl")

function run55(line)
    k,n,seed,_,base,_,_,_,_,total = parse.(Int,split(line,','))
    a = teacher45(Xoshiro(seed),n,k)
    for (policy,cap) in (("64",64),("all",n))
        rng = Xoshiro(seed+10000)
        rand(rng,E24[2:end],n,24)
        calls = Ref(0)
        r = learn54(x->(calls[]+=1; eval26(a,x)),n,rng,cap)
        @assert canonical26(a)==canonical26(r.tree) && r.calls==calls[]
        @assert all(r.hits .<= r.tries) && sum(r.hits)+r.full<=r.retargets
        println(join((k,n,seed,policy,base,r.calls,r.pair_calls,sum(r.tries),r.stops,
            r.full,total-base+r.calls,sum(r.hits[1:16]),sum(r.hits[17:min(64,end)]),
            sum(r.hits[65:end])),','))
        flush(stdout)
    end
end

println("eighths,n,seed,policy,base,calls,pairs,tries,stops,full,total,hits1_16,hits17_64,hits65plus")
for line in readlines(joinpath(@__DIR__,"results","r54.csv"))[2:end]
    isempty(ARGS) || split(line,',')[3]==only(ARGS) || continue
    run55(line)
end
