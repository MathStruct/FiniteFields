include("r45_experiment.jl")

# Map proposal IDs to teacher IDs only while the prefix is correct.
function locate47(a,trace)
    n = length(a.edges)+1
    parent = zeros(Int,2n-1)
    for (t,(i,j)) in enumerate(a.edges)
        parent[i] = parent[j] = n+t
    end
    offset(i) = i<=n ? zero(GF16) : a.offsets[i-n]
    nodes = collect(1:n)
    active = BitSet(nodes)
    for (t,(i,j,u,v)) in enumerate(trace)
        l,r = nodes[i],nodes[j]
        parent[l]==parent[r] || return (:structure,t,i,j,u,v)
        (u,v)==(offset(l),offset(r)) || return (:offset,t,i,j,u,v)
        push!(nodes,parent[l])
        delete!(active,i)
        delete!(active,j)
        push!(active,n+t)
    end
    for i in active, j in active
        i<j || continue
        l,r = nodes[i],nodes[j]
        parent[l]==parent[r] && return (:stall,length(trace)+1,i,j,offset(l),offset(r))
    end
    error("no divergence or stalled sibling pair")
end

function evidence47(a,x,trace)
    kind,step,i,j,u,v = locate47(a,trace)
    n,m = size(x)
    groups = [(raw=x[h,:],rep=fill(h,m),scale=ones(GF16,m)) for h in 1:n]
    for (p,q,s,t) in trace[1:step-1]
        push!(groups,merge37(groups[p],groups[q],s,t))
    end
    l,r = groups[i],groups[j]
    function probe(h,k)
        z = x[:,k]
        y = eval26(a,z)
        z[h] += one(GF16)
        y+eval26(a,z)
    end
    function countblock(block)
        rows = bad = 0
        for k in block
            (iszero(l.scale[k]) || iszero(r.scale[k])) && continue
            A = probe(l.rep[k],k)/l.scale[k]
            B = probe(r.rep[k],k)/r.scale[k]
            rows += !iszero(A) || !iszero(B)
            bad += A*(l.raw[k]+u) != B*(r.raw[k]+v)
        end
        rows,bad
    end
    counts = map(countblock,(1:24,25:48,49:96,97:192))
    passes = !isnothing(fit37(l,r,i<=n,j<=n,probe,8))
    (;kind,step,i,j,rows=first.(counts),bad=last.(counts),passes)
end

function replay47(k,n,seed)
    a = teacher45(Xoshiro(seed),n,k)
    f = x->eval26(a,x)
    rng = Xoshiro(seed+10000)
    trace = Tuple{Int,Int,GF16,GF16}[]
    observe(i,j,u,v) = push!(trace,(i,j,u,v))
    selected = Ref(3)
    fitter(a,b,l,r,probe,extra,rows) =
        fit37(a,b,l,r,probe,target42(l,r,extra,selected[]),rows)
    function proposer(x,y,probe,extra,rows)
        extra==3 && size(x,2)==24 && (selected[] = floor44(probe,n))
        empty!(trace)
        propose37(x,y,probe,extra,rows;fitter,observe)
    end
    state = discover37(f,n,rng;proposer)
    @assert isnothing(state.tree)
    extension = Xoshiro(rand(copy(rng),UInt64))
    for _ in 1:2
        state = discover37(f,n,extension;proposer,previous=state)
        @assert isnothing(state.tree)
    end
    x = hcat(state.x,rand(extension,E24[2:end],n,96))
    (;state.discovery,evidence47(a,x,trace)...)
end
