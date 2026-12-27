include("r27_experiment.jl")

# Replay the complete transcript locally, including every +1 probe.
function matches28(tree,x,y,d)
    for k in eachindex(y)
        z = x[:,k]
        eval26(tree,z)==y[k] || return false
        for i in eachindex(z)
            z[i] += one(GF16)
            eval26(tree,z)==y[k]+d[i,k] || return false
            z[i] += one(GF16)
        end
    end
    true
end

function learn28(f,n,rng;start=2,limit=24)
    n>=2 && ispow2(n) || throw(ArgumentError("expected power of two ≥ 2"))
    adaptive28(solve27,f,n,rng,start,limit)
end

function adaptive28(solve,f,n,rng,start,limit)
    2<=start<=limit || throw(ArgumentError("invalid prefix range"))
    x = rand(rng,E24[2:end],n,limit)
    d = similar(x)
    y = GF16[]
    rejected = checks = 0
    for k in 1:limit
        push!(y,f(x[:,k]))
        for i in 1:n
            z = x[:,k]
            z[i] += one(GF16)
            d[i,k] = f(z)+y[k]
        end
        k<start && continue
        groups = [(order=[i],raw=x[i,1:k],d=d[i,1:k],valid=trues(k)) for i in 1:n]
        tree,_ = solve(groups,y,n,k,k*(n+1))
        isnothing(tree) && continue
        if matches28(tree,x,y,d)
            checks += 1
            hits = 0
            for _ in 1:16
                z = rand(rng,E24,n)
                hits += f(z)==eval26(tree,z)
            end
            if hits==16
                return (;tree,points=k,calls=k*(n+1)+16checks,rejected,checks)
            end
        end
        rejected += 1
    end
    (;tree=nothing,points=limit,calls=limit*(n+1)+16checks,rejected,checks)
end
