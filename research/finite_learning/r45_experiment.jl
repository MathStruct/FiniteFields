include("r44_experiment.jl")

# k specifies the fraction k/8 of remaining leaves assigned to pairs,
# rounded down to a whole number of pairs.
function teacher45(rng,n::Int,k::Int)
    n>=2 && 0<=k<=8 || throw(ArgumentError("invalid width or pair fraction"))
    leaves = randperm(rng,n)
    edges = [(pop!(leaves),pop!(leaves))]
    spine = n+1
    pairs = fld((n-2)*k,16)
    for slot in randperm(rng,n-2-pairs)
        side = pop!(leaves)
        if slot<=pairs
            push!(edges,(side,pop!(leaves)))
            side = n+length(edges)
        end
        push!(edges,(spine,side))
        spine = n+length(edges)
    end
    Tree29(edges,rand(rng,E24[2:end],n-1))
end
