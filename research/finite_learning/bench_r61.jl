include("bench_r60.jl")
include("r61_experiment.jl")

# Balance position and adjacent treatments within rounds across each teacher’s four rounds.
order61(rep) = ntuple(i->mod1((1,2,4,3)[i]+rep-1,4),4)

function run61(seed)
    println("eighths,n,seed,block,shape_pos,rep,position,version,reordered,calls,full,attempts,seconds,bytes,gc_seconds,compile_seconds,batch_seconds,batch_bytes,batch_compile")
    references = Dict()
    for group in Iterators.partition(schedule60(seed),4)
        (;k,n,block,shape_pos,rep) = first(group)
        a = teacher45(Xoshiro(seed),n,k)
        b = byheight61(a)
        @assert canonical26(a)==canonical26(b)
        rng = Xoshiro(seed)
        inputs = [rand(rng,E24,n) for _ in 1:8192]
        expected = map(oracle58(a),inputs)
        for round in rep:rep+1
            for (pos,id) in enumerate(order61(round+seed))
                version = isodd(id) ? 58 : 59
                reordered = id>2
                factory = version==58 ? oracle58 : oracle59
                m,stats = measure59(factory,reordered ? b : a,n,seed,inputs,expected)
                check = (m.calls,m.full,stats)
                @assert get!(references,(k,n),check)==check
                println(join((k,n,seed,block,shape_pos,round,pos,version,Int(reordered),values(m)...),','))
                flush(stdout)
            end
        end
    end
end

if abspath(PROGRAM_FILE)==@__FILE__
    redirect_stdout(devnull) do
        run59(Int[])
    end
    run61(parse(Int,only(ARGS)))
end
