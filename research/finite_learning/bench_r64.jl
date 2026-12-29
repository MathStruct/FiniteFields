include("bench_r63.jl")

order64(seed,rep) = iseven(seed+rep) ? (37,63) : (63,37)

function timed64(learn::F,f,n,rng) where F
    GC.gc()
    @timed learn(f,n,rng)
end

function measure64(version,a,n,seed)
    learn = version == 37 ? learn37 : learn63
    m = timed64(learn,x->eval26(a,x),n,Xoshiro(seed+10000))
    r = m.value
    @assert canonical26(r.tree) == canonical26(a)
    @assert r.calls == r.discovery+r.certificate+r.fallback
    (;r.discovery,r.certificate,r.fallback,r.calls,seconds=m.time,m.bytes,
      gc=m.gctime,compile=m.compile_time)
end

function bench64(seed)
    for k in (0,8), v in (37,63)
        m = measure64(v,teacher45(Xoshiro(6301),128,k),128,6301)
        @assert iszero(m.fallback) == (k==0)
    end
    println("seed,n,k,rep,pos,version,discovery,certificate,fallback,calls,seconds,bytes,gc,compile")
    for n in (128,256,512), k in (0,4,8)
        a = teacher45(Xoshiro(seed),n,k)
        for rep in 1:4, (pos,v) in enumerate(order64(seed,rep))
            m = measure64(v,a,n,seed)
            println(join((seed,n,k,rep,pos,v,values(m)...),','))
        end
        flush(stdout)
    end
end

abspath(PROGRAM_FILE) == (@__FILE__) && bench64(parse(Int,only(ARGS)))
