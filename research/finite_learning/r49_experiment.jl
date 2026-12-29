include("r45_experiment.jl")

function compare49(f,x,A,r)
    y = f(x)
    t = GF16[y]
    y==r[1] || return t
    for (j,i) in enumerate(A)
        x[i] += one(GF16)
        d = f(x)+y
        x[i] += one(GF16)
        push!(t,d)
        d==r[j+1] || break
    end
    t
end

learn49(oracle,n,rng) = search33(oracle,n,rng,compare49)
