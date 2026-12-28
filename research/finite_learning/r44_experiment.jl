include("r43_experiment.jl")

function floor44(probe,n)
    zeros_seen = sum(iszero(probe(i,k)) for k in 1:3, i in 1:n)
    10zeros_seen <= 3n ? 5 : 3
end

learn44(f,n,rng) = learn43(f,n,rng;selector=floor44)
