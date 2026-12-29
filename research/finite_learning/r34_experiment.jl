include("r33_experiment.jl")

# Assign each gate a nonzero output different from its offset, so its
# product can split into two nonzero child targets.
function live34(a)
    n = length(a.edges)+1
    shift = vcat(zeros(GF16,n),a.offsets)
    values = similar(shift)
    values[end] = first(v for v in E24 if !iszero(v) && v!=shift[end])
    for k in reverse(eachindex(a.edges))
        i,j = a.edges[k]
        p = values[n+k]+shift[n+k]
        values[i] = first(v for v in E24 if !iszero(v) && v!=shift[i] && p/v!=shift[j])
        values[j] = p/values[i]
    end
    values[1:n]
end

function certify34(f,a)
    x = live34(a)
    matches() = f(x)==eval26(a,x)
    matches() || return false
    for i in eachindex(x)
        x[i] += one(GF16)
        matches() || return false
        for j in 1:i-1
            x[j] += one(GF16)
            matches() || return false
            x[j] += one(GF16)
        end
        x[i] += one(GF16)
    end
    true
end

function finish34(f,n,rng,tree,verify=certify34,recover=learn33)
    calls = Ref(0)
    if !isnothing(tree) && verify(x->(calls[]+=1; f(x)),tree)
        return (;tree,certificate=calls[],fallback=0)
    end
    r = recover(f,n,rng)
    (;tree=r.tree,certificate=calls[],fallback=r.calls)
end

"""Exact recovery for noiseless Tree29 teachers with nonzero offsets."""
function learn34(f,n,rng)
    proposal = learn29(f,n,rng)
    r = finish34(f,n,rng,proposal.tree)
    discovery = proposal.calls
    (;r...,discovery,calls=discovery+r.certificate+r.fallback)
end
