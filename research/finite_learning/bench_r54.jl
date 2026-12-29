include("r54_experiment.jl")

function run54(line)
    fields = split(line,',')
    k,n,seed,cap,base,pairs,targets,full,total = parse.(Int,fields[1:9])
    a = teacher45(Xoshiro(seed),n,k)
    rng = Xoshiro(seed+10000)
    rand(rng,E24[2:end],n,24)
    calls = Ref(0)
    r = learn54(x->(calls[]+=1; eval26(a,x)),n,rng,cap)
    @assert canonical26(a)==canonical26(r.tree) && r.calls==calls[]
    @assert (targets,full)==(r.retargets,r.full)
    @assert fields[10:11]==[join(r.tries,':'),join(r.hits,':')]
    @assert 0<=base-r.calls==pairs-r.pair_calls
    println(join((k,n,seed,base,r.calls,r.pair_calls,sum(r.tries),r.stops,full,total-base+r.calls),','))
    flush(stdout)
end

println("eighths,n,seed,base,calls,pairs,tries,stops,full,total")
for line in readlines(joinpath(@__DIR__,"results","r52.csv"))[2:end]
    fields = split(line,',')
    fields[4]=="16" || continue
    isempty(ARGS) || fields[3]==only(ARGS) || continue
    run54(line)
end
