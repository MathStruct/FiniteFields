include("r54_experiment.jl")

function order56(n,seed,rep)
    caps = isodd(seed) ? [16,64,n] : [n,64,16]
    circshift(caps,seed-5601+rep-1)
end

function measure56(a,n,seed,cap)
    rng = Xoshiro(seed+10000)
    rand(rng,E24[2:end],n,24)
    GC.gc()
    t = @timed learn54(x->eval26(a,x),n,rng,cap)
    r = t.value
    @assert canonical26(a)==canonical26(r.tree)
    (;r.calls,r.full,seconds=t.time,bytes=t.bytes,gc_seconds=t.gctime)
end

function run56(seeds)
    for cap in (16,64,128)
        measure56(teacher45(Xoshiro(5600),128,8),128,5600,cap)
    end
    println("eighths,n,seed,rep,position,cap,calls,full,seconds,bytes,gc_seconds")
    for seed in seeds, n in (256,512), k in (4,8)
        a = teacher45(Xoshiro(seed),n,k)
        counts = Dict{Int,Tuple{Int,Int}}()
        for rep in 1:3, (pos,cap) in enumerate(order56(n,seed,rep))
            m = measure56(a,n,seed,cap)
            @assert get!(counts,cap,(m.calls,m.full))==(m.calls,m.full)
            println(join((k,n,seed,rep,pos,cap,values(m)...),','))
            flush(stdout)
        end
    end
end

if abspath(PROGRAM_FILE)==@__FILE__
    run56(isempty(ARGS) ? (5601:5606) : [parse(Int,only(ARGS))])
end
