include("r34_experiment.jl")

"""R35 verification against a noiseless Tree29 teacher with nonzero offsets."""
certify36(f,a) = verify36(f,a,live34(a),f,i->f)

function verify36(f,a,x,base,single)
    any(iszero,@view a.offsets[1:end-1]) && return false
    n = length(x)
    matches() = f(x)==eval26(a,x)
    base(x)==eval26(a,x) || return false
    for i in 1:n
        x[i] += one(GF16)
        single(i)(x)==eval26(a,x) || return false
        x[i] += one(GF16)
    end
    function pair(i,j)
        x[i] += one(GF16)
        x[j] += one(GF16)
        ok = matches()
        x[i] += one(GF16)
        x[j] += one(GF16)
        ok
    end
    rep = collect(1:2n-1)
    for (k,(i,j)) in enumerate(a.edges)
        rep[n+k] = rep[i]
        pair(rep[i],rep[j]) || return false
        # Each internal child needs its other representative against its sibling.
        for (child,sibling) in ((i,j),(j,i))
            if child>n
                right = a.edges[child-n][2]
                pair(rep[right],rep[sibling]) || return false
            end
        end
    end
    true
end

function learn36(f,n,rng)
    proposal = learn29(f,n,rng)
    r = finish34(f,n,rng,proposal.tree,certify36)
    discovery = proposal.calls
    (;r...,discovery,calls=discovery+r.certificate+r.fallback)
end
