include("bench_r65.jl")

function bench66(seed)
    println("seed,n,levels,blocks,discovery,certificate,status")
    for n in (512,768), level in 2:8
        m = probe66(seed,n,level)
        println(join((seed,n,level,n>>level,values(m)...),','))
        flush(stdout)
    end
end

function teacher66(seed,n,level)
    n in (512,768) && level in 2:8 || throw(ArgumentError("outside R66 grid"))
    a = teacher65(Xoshiro(seed),n,:balanced)
    m = n >> level
    edges = a.edges[1:n-m]
    roots = (2n-2m+1):(2n-m)
    foldl(roots) do i,j
        push!(edges,(i,j))
        n+length(edges)
    end
    Tree29(edges,a.offsets)
end

function probe66(seed,n,level)
    a = teacher66(seed,n,level)
    probes = Ref(0)
    f = x -> (probes[] += 1; eval26(a,x))
    stop(f,n,rng) = (;tree=nothing,calls=0)
    r = learn37(f,n,Xoshiro(seed+10000),stop)
    @assert probes[] == r.calls == r.discovery+r.certificate
    status = isnothing(r.tree) ? (iszero(r.certificate) ? :missing : :rejected) : :certified
    if status == :certified
        @assert canonical26(r.tree) == canonical26(a)
        @assert r.certificate == 3n-2
    end
    (;r.discovery,r.certificate,status)
end

abspath(PROGRAM_FILE) == (@__FILE__) && bench66(parse(Int,only(ARGS)))
