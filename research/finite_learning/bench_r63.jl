include("r63_experiment.jl")

function run63(learn,a,n,seed)
    probes = Ref(0)
    f = x -> (probes[] += 1; eval26(a,x))
    r = learn(f,n,Xoshiro(seed+10000))
    @assert canonical26(r.tree) == canonical26(a)
    @assert probes[] == r.calls == r.discovery+r.certificate+r.fallback
    r
end

function pair63(n,k,seed)
    a = teacher45(Xoshiro(seed),n,k)
    b,r = (run63(learn,a,n,seed) for learn in (learn37,learn63))
    @assert b.discovery == r.discovery && b.certificate == r.certificate
    @assert iszero(b.fallback) == iszero(r.fallback)
    (;seed,n,k,r.discovery,r.certificate,old=b.fallback,new=r.fallback,base=b.calls,r.calls)
end

if abspath(PROGRAM_FILE) == @__FILE__
    seed = parse(Int,only(ARGS))
    println("seed,n,k,discovery,certificate,old,new,base,calls")
    for n in (128,256,512), k in (0,4,8)
        println(join(values(pair63(n,k,seed)),','))
    end
end
