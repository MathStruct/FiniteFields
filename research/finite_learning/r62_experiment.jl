# Input is teacher45's original order. Each spine attachment has one
# left spine child and either a leaf or an independent pair on its right.
function ahead62(a::Tree29,d::Int)
    d>=0 || throw(ArgumentError("negative lookahead"))
    n = length(a.edges)+1
    spine = findall(e->e[1]>n,a.edges)
    order = [1]
    emitted = 0
    for (s,t) in enumerate(spine)
        while emitted < length(spine) && emitted-s < d
            emitted += 1
            right = a.edges[spine[emitted]][2]
            right>n && push!(order,right-n)
        end
        push!(order,t)
    end
    @assert isperm(order) && length(order)==n-1
    index = collect(1:2n-1)
    for (t,old) in enumerate(order)
        index[n+old] = n+t
    end
    edges = [(index[i],index[j]) for (i,j) in a.edges[order]]
    Tree29(edges,a.offsets[order])
end
