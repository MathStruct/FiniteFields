include("r37_experiment.jl")

# Proposed node numbers follow acceptance order, independent of teacher order.
function label41(a,trace,root)
    n = length(a.edges)+1
    parent = zeros(Int,2n-1)
    for (t,(i,j)) in enumerate(a.edges)
        parent[i] = parent[j] = n+t
    end
    offset(i) = i<=n ? zero(GF16) : a.offsets[i-n]
    nodes = collect(1:n)
    for (t,(i,j,u,v)) in enumerate(trace)
        l,r = nodes[i],nodes[j]
        internal = (l>n)+(r>n)
        parent[l]==parent[r] || return (:structure,t,internal)
        (u,v)==(offset(l),offset(r)) || return (:offset,t,internal)
        push!(nodes,parent[l])
    end
    length(trace)<n-1 && return (:stall,length(trace)+1,-1)
    isnothing(root) && return (:root_stall,n,-1)
    root==last(a.offsets) ? (:exact,0,-1) : (:root,n,-1)
end

function trace41(a,rng,start)
    n = length(a.edges)+1
    trace = Tuple{Int,Int,GF16,GF16}[]
    observe(i,j,u,v) = push!(trace,(i,j,u,v))
    proposer(args...) = propose37(args...;observe)
    r = discover37(x->eval26(a,x),n,rng;dense=start,start,proposer,last_target=start)
    root = isnothing(r.tree) ? nothing : last(r.tree.offsets)
    kind,step,internal = label41(a,trace,root)
    (;tree=r.tree,discovery=r.discovery,third=count(r.seen[:,3]),accepted=length(trace),kind,step,internal)
end
