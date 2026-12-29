# Stable height order keeps leaves fixed and puts every child before its parent.
function byheight61(a::Tree29)
    n = length(a.edges)+1
    height = zeros(Int,2n-1)
    for (t,(i,j)) in enumerate(a.edges)
        height[n+t] = 1+max(height[i],height[j])
    end
    order = sortperm(height[n+1:end])
    index = collect(1:2n-1)
    for (t,old) in enumerate(order)
        index[n+old] = n+t
    end
    edges = [(index[i],index[j]) for (i,j) in a.edges[order]]
    Tree29(edges,a.offsets[order])
end
