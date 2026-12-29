include("r58_experiment.jl")

# One serial caller per oracle. Tree29 numbers gates in evaluation order.
function oracle59(tree::Tree29)
    n = length(tree.edges)+1
    v = Vector{GF16}(undef,2n-1)
    function evaluate(x)
        length(x)==n || throw(DimensionMismatch("expected $n leaves"))
        copyto!(v,1,x,1,n)
        for (k,(i,j)) in enumerate(tree.edges)
            v[n+k] = v[i]*v[j]+tree.offsets[k]
        end
        last(v)
    end
end
