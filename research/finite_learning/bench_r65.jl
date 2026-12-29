include("bench_r64.jl")

function bench65(seed)
    for k in (0,8), v in (37,63)
        m = measure64(v,teacher45(Xoshiro(6301),128,k),128,6301)
        @assert iszero(m.fallback) == (k==0)
    end
    println("seed,n,shape,rep,pos,version,discovery,certificate,fallback,calls,seconds,bytes,gc,compile")
    for n in (512,768), shape in (:pairs,:quartets,:balanced)
        a = teacher65(Xoshiro(seed),n,shape)
        for rep in 1:2, (pos,v) in enumerate(order64(seed,rep))
            m = measure64(v,a,n,seed)
            println(join((seed,n,shape,rep,pos,v,values(m)...),','))
            flush(stdout)
        end
    end
end

function teacher65(rng,n,shape)
    n>=4 && n%4==0 || throw(ArgumentError("expected a multiple of four"))
    shape==:pairs && return teacher45(rng,n,8)
    shape in (:quartets,:balanced) || throw(ArgumentError("unknown shape"))
    edges = Tuple{Int,Int}[]
    joinnodes(i,j) = (push!(edges,(i,j)); n+length(edges))
    nodes = randperm(rng,n)
    for level in 1:ceil(Int,log2(n))
        next = [joinnodes(nodes[i],nodes[i+1]) for i in 1:2:length(nodes)-1]
        isodd(length(nodes)) && push!(next,last(nodes))
        nodes = next
        if shape==:quartets && level==2
            foldl(joinnodes,nodes)
            break
        end
    end
    Tree29(edges,rand(rng,E24[2:end],n-1))
end

abspath(PROGRAM_FILE) == (@__FILE__) && bench65(parse(Int,only(ARGS)))
