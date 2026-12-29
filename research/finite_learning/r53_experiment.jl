include("r52_experiment.jl")

function order53(A,r,S,row)
    seen = Set{GF16}()
    distinct = Int[]
    repeats = Int[]
    i = first(S)
    for j in eachindex(A)
        j in S && continue
        # At the common ancestor both child derivatives and the outer
        # multiplier are nonzero by liveness. Their product is row[j].
        label = r[i+1]*r[j+1]/row[j]
        push!(label in seen ? repeats : distinct,j)
        push!(seen,label)
    end
    append!(distinct,repeats)
end

function learn53(oracle,n,rng)
    changed = Ref(0)
    function order(A,r,S,row)
        partners = order53(A,r,S,row)
        original = Iterators.filter(j->!(j in S),eachindex(A))
        changed[] += any(a!=b for (a,b) in Iterators.take(zip(partners,original),4))
        partners
    end
    result = learn52(oracle,n,rng,4;order)
    (;result...,changed=changed[])
end
