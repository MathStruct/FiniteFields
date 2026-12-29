include("r57_experiment.jl")

function learn58(oracle,n,rng,cap)
    moves = Tuple{GF16,GF16}[]
    sizehint!(moves,(length(E24)-1)^2)
    search54(oracle,n,rng,cap,moves,Val(true))
end
