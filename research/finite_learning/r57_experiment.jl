include("r54_experiment.jl")

function candidates54(moves::Vector{Tuple{GF16,GF16}},r,row,i,j)
    empty!(moves)
    for u in E24, v in E24
        !iszero(u) && !iszero(v) &&
            !iszero(r[i+1]+v*row[j]) && !iszero(r[j+1]+u*row[j]) &&
            push!(moves,(u,v))
    end
    moves
end

function learn57(oracle,n,rng,cap)
    # One private buffer per search. Filtering preserves enumeration order.
    moves = Tuple{GF16,GF16}[]
    sizehint!(moves,(length(E24)-1)^2)
    search54(oracle,n,rng,cap,moves)
end
