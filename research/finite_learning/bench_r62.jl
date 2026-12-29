include("bench_r61.jl")
include("r62_experiment.jl")

function run62(seed)
    println("eighths,n,seed,block,shape_pos,rep,position,version,distance,calls,full,attempts,seconds,bytes,gc_seconds,compile_seconds,batch_seconds,batch_bytes,batch_compile")
    references = Dict()
    for group in Iterators.partition(schedule60(seed),4)
        (;k,n,block,shape_pos,rep) = first(group)
        a = teacher45(Xoshiro(seed),n,k)
        trees = [ahead62(a,d) for d in (0,1,2,4)]
        @assert all(b->canonical26(a)==canonical26(b),trees)
        rng = Xoshiro(seed)
        inputs = [rand(rng,E24,n) for _ in 1:8192]
        expected = map(oracle58(a),inputs)
        for round in rep:rep+1
            for version in (iseven(round+seed) ? (58,59) : (59,58))
                for (pos,id) in enumerate(order61(round+seed))
                    distance = (0,1,2,4)[id]
                    factory = version==58 ? oracle58 : oracle59
                    m,stats = measure59(factory,trees[id],n,seed,inputs,expected)
                    check = (m.calls,m.full,stats)
                    @assert get!(references,(k,n),check)==check
                    println(join((k,n,seed,block,shape_pos,round,pos,version,distance,values(m)...),','))
                    flush(stdout)
                end
            end
        end
    end
end

if abspath(PROGRAM_FILE)==@__FILE__
    redirect_stdout(devnull) do
        run59(Int[])
    end
    run62(parse(Int,only(ARGS)))
end
