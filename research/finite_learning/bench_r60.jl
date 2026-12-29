include("bench_r59.jl")

function schedule60(seed)
    rows = NamedTuple[]
    for block in 1:2
        forward = iseven(seed+block)
        for n in (forward ? (256,512) : (512,256))
            for (shape_pos,k) in enumerate(forward ? (4,8) : (8,4))
                for rep in (2block-1):2block
                    order = iseven(seed+rep) ? (58,59) : (59,58)
                    for (pos,version) in enumerate(order)
                        push!(rows,(;k,n,seed,block,shape_pos,rep,pos,version))
                    end
                end
            end
        end
    end
    rows
end

function run60(seed)
    println("eighths,n,seed,block,shape_pos,rep,position,version,calls,full,attempts,seconds,bytes,gc_seconds,compile_seconds,batch_seconds,batch_bytes,batch_compile")
    references = Dict()
    for group in Iterators.partition(schedule60(seed),4)
        (;k,n) = first(group)
        a = teacher45(Xoshiro(seed),n,k)
        rng = Xoshiro(seed)
        inputs = [rand(rng,E24,n) for _ in 1:8192]
        expected = map(oracle58(a),inputs)
        for row in group
            factory = row.version==58 ? oracle58 : oracle59
            m,stats = measure59(factory,a,n,seed,inputs,expected)
            check = (m.calls,m.full,stats)
            @assert get!(references,(k,n),check)==check
            println(join((values(row)...,values(m)...),','))
            flush(stdout)
        end
    end
end

if abspath(PROGRAM_FILE)==@__FILE__
    redirect_stdout(devnull) do
        run59(Int[]) # R59 warmup only
    end
    run60(parse(Int,only(ARGS)))
end
