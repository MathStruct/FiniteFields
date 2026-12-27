include("r28_experiment.jl")

# Gate i has index n+i. Children precede their parent.
struct Tree29
    edges::Vector{Tuple{Int,Int}}
    offsets::Vector{GF16}
end
Base.isequal(a::Tree29,b::Tree29) = a.edges==b.edges && a.offsets==b.offsets
Base.hash(t::Tree29,h::UInt) = hash(t.edges,hash(t.offsets,h))

function teacher29(rng,n,shape;nonzero=false)
    n>=2 && shape in (:random,:comb) || throw(ArgumentError("invalid tree"))
    active = randperm(rng,n)
    edges = Tuple{Int,Int}[]
    for i in 1:n-1
        take() = shape==:comb ? pop!(active) : popat!(active,rand(rng,eachindex(active)))
        push!(edges,(take(),take()))
        push!(active,n+i)
    end
    Tree29(edges,rand(rng,nonzero ? E24[2:end] : E24,n-1))
end

function eval26(tree::Tree29,x)
    v = copy(x)
    for (k,(i,j)) in enumerate(tree.edges)
        push!(v,v[i]*v[j]+tree.offsets[k])
    end
    last(v)
end

function canonical26(tree::Tree29,layout=false)
    sets = [[i] for i in 1:length(tree.edges)+1]
    out = Dict{Vector{Int},GF16}()
    for (k,(i,j)) in enumerate(tree.edges)
        s = sort(vcat(sets[i],sets[j]))
        push!(sets,s)
        c = tree.offsets[k]
        if layout || !iszero(c) || k==length(tree.edges)
            out[s] = layout ? zero(GF16) : c
        end
    end
    out
end

function firstpair29(groups)
    for i in eachindex(groups), j in i+1:length(groups)
        l,r = groups[i],groups[j]
        a,b = length(l.order)==1,length(r.order)==1
        fit = pair27(l,r,a && b,a != b)
        isnothing(fit) || return (i,j,fit...)
    end
    nothing
end

function solve29(groups,y,n,samples,calls)
    ids = collect(1:n)
    edges = Tuple{Int,Int}[]
    offsets = zeros(GF16,n-1)
    for k in 1:n-1
        match = firstpair29(groups)
        isnothing(match) && return nothing,calls
        i,j,u,v = match
        push!(edges,(ids[i],ids[j]))
        ids[i]>n && (offsets[ids[i]-n] = u)
        ids[j]>n && (offsets[ids[j]-n] = v)
        parent = merge27(groups[i],groups[j],u,v,samples)
        deleteat!(groups,(i,j))
        deleteat!(ids,(i,j))
        pushfirst!(groups,parent)
        pushfirst!(ids,n+k)
    end
    h = y + only(groups).raw
    allequal(h) || return nothing,calls
    offsets[end] = first(h)
    Tree29(edges,offsets),calls
end

function learn29(f,n,rng;start=2,limit=24)
    n>=2 || throw(ArgumentError("expected at least two inputs"))
    adaptive28(solve29,f,n,rng,start,limit)
end
