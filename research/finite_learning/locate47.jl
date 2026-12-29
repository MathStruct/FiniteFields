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
