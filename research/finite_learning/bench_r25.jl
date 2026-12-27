include("r25_experiment.jl")
function run25()
    println("seed,n,teacher,known_recovered,unresolved,fits,functions,topology_recovered,function_recovered,seconds")
    for seed in 2501:2600
        rng = Xoshiro(seed)
        id = rand(rng,eachindex(trees25))
        t = trees25[id]
        p = ntuple(_->rand(rng,E24),7)
        data = map(1:32) do _
            x = ntuple(_->rand(rng,E24),8)
            (x,tree24(products25(x,t),p))
        end
        for n in (15,16,17,18,20,24,32)
            rows = data[1:n]
            known = lifted24([(products25(x,t),y) for (x,y) in rows])[2]
            fits,u = learn25(rows)
            trials = [@timed learn25(rows) for _ in 1:5]
            @assert all(a->a.compile_time==0 && a.value==(fits,u),trials)
            seconds = sort([a.time for a in trials])[3]
            @assert isnothing(known) || known==p
            @assert ((t,p) in fits) == !isnothing(known)
            @assert u>0 || (t,p) in fits
            k = length(unique(signature25.(fits)))
            println(join((seed,n,id,known==p,u,length(fits),k,u==0 && length(fits)==1,u==0 && k==1,seconds),','))
        end
    end
end
run25()
