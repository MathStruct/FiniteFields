include("r59_experiment.jl")

function batch59(f,inputs,out)
    for i in eachindex(inputs)
        out[i] = f(inputs[i])
    end
end

function measure59(factory,a,n,seed,inputs,expected)
    rng = Xoshiro(seed+10000)
    rand(rng,E24[2:end],n,24)
    out = similar(expected)
    f = factory(a)
    GC.gc()
    b = @timed batch59(f,inputs,out)
    @assert out == expected
    GC.gc()
    # Include construction of a fresh oracle in full recovery.
    t = @timed learn58(factory(a),n,rng,n)
    r = t.value
    @assert canonical26(a)==canonical26(r.tree)
    (;r.calls,r.full,attempts=sum(r.tries),seconds=t.time,bytes=t.bytes,
      gc_seconds=t.gctime,compile_seconds=t.compile_time,
      batch_seconds=b.time,batch_bytes=b.bytes,batch_compile=b.compile_time),
      (r.tries,r.hits,r.stops)
end

oracle58(a) = x->eval26(a,x)

function run59(seeds)
    println("eighths,n,seed,rep,position,version,calls,full,attempts,seconds,bytes,gc_seconds,compile_seconds,batch_seconds,batch_bytes,batch_compile")
    for (seed,n,k) in Iterators.flatten((((5600,128,8),),Iterators.product(seeds,(256,512),(4,8))))
        a = teacher45(Xoshiro(seed),n,k)
        rng = Xoshiro(seed)
        inputs = [rand(rng,E24,n) for _ in 1:8192]
        expected = map(oracle58(a),inputs)
        reference = nothing
        for rep in 1:(n==128 ? 1 : 3)
            order = iseven(seed+rep) ? (oracle58,oracle59) : (oracle59,oracle58)
            for (pos,factory) in enumerate(order)
                m,stats = measure59(factory,a,n,seed,inputs,expected)
                check = (m.calls,m.full,stats)
                isnothing(reference) && (reference = check)
                @assert reference == check
                n==128 && continue
                println(join((k,n,seed,rep,pos,factory===oracle58 ? 58 : 59,values(m)...),','))
                flush(stdout)
            end
        end
    end
end

if abspath(PROGRAM_FILE)==@__FILE__
    run59(isempty(ARGS) ? (5601:5606) : [parse(Int,only(ARGS))])
end
