include("r57_experiment.jl")

function measure57(learner,a,n,seed)
    rng = Xoshiro(seed+10000)
    rand(rng,E24[2:end],n,24)
    GC.gc()
    t = @timed learner(x->eval26(a,x),n,rng,n)
    r = t.value
    @assert canonical26(a)==canonical26(r.tree)
    (;r.calls,r.full,attempts=sum(r.tries),seconds=t.time,bytes=t.bytes,
      gc_seconds=t.gctime,compile_seconds=t.compile_time), (r.tries,r.hits,r.stops)
end

function run57(seeds)
    for learner in (learn54,learn57)
        measure57(learner,teacher45(Xoshiro(5600),128,8),128,5600)
    end
    println("eighths,n,seed,rep,position,version,calls,full,attempts,seconds,bytes,gc_seconds,compile_seconds")
    for seed in seeds, n in (256,512), k in (4,8)
        a = teacher45(Xoshiro(seed),n,k)
        order = isodd(seed) ? (learn54,learn57) : (learn57,learn54)
        reference = nothing
        for rep in 1:3, (pos,learner) in enumerate(order)
            m,stats = measure57(learner,a,n,seed)
            check = (m.calls,m.full,stats)
            isnothing(reference) && (reference = check)
            @assert reference == check
            println(join((k,n,seed,rep,pos,learner===learn54 ? 54 : 57,values(m)...),','))
            flush(stdout)
        end
    end
end

if abspath(PROGRAM_FILE)==@__FILE__
    run57(isempty(ARGS) ? (5601:5606) : [parse(Int,only(ARGS))])
end
