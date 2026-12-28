include("r33_experiment.jl")

function run33()
    println("shape,n,seed,method,calls,retargets,pair_calls,seconds,exact")
    for n in (32,64,128,256,512), shape in (:random,:comb), seed in 2901:2910
        a = teacher29(Xoshiro(seed),n,shape;nonzero=true)
        for method in (learn29,learn33)
            trial() = method(x->eval26(a,x),n,Xoshiro(seed+10000))
            warm = trial()
            t = @timed trial()
            r = t.value
            @assert isequal(warm,r) && t.compile_time==0
            exact = !isnothing(r.tree) && canonical26(a)==canonical26(r.tree)
            println(join((shape,n,seed,method,r.calls,get(r,:retargets,""),
                          get(r,:pair_calls,""),t.time,exact),','))
            flush(stdout)
        end
    end
end
run33()
