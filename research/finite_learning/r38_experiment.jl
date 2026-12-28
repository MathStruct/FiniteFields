include("r37_experiment.jl")

# Discovery columns already have nonzero leaves. The root may vanish.
function live38(a,x)
    v = copy(x)
    for (k,(i,j)) in enumerate(a.edges)
        k==length(a.edges) && break
        w = v[i]*v[j]+a.offsets[k]
        iszero(w) && return false
        push!(v,w)
    end
    true
end

function finish38(f,n,rng,tree,x,y,d,seen,base)
    reused = Ref(0)
    function verify(query,a)
        best = score = 0
        for k in eachindex(base)
            base[k] || continue
            hits = 1+count(@view seen[:,k])
            if hits>score && live38(a,x[:,k])
                best,score = k,hits
                score==n+1 && break
            end
        end
        best==0 && return certify36(query,a)
        function cached(z)
            reused[] += 1
            y[best]
        end
        single(i) = seen[i,best] ? (z->cached(z)+d[i,best]) : query
        verify36(query,a,x[:,best],cached,single)
    end
    r = finish34(f,n,rng,tree,verify)
    (;r...,reused=reused[])
end

function learn38(f,n,rng)
    (;tree,x,y,d,seen,base,discovery) = discover37(f,n,rng)
    r = finish38(f,n,rng,tree,x,y,d,seen,base)
    (;r...,discovery,bases=count(base),targeted=discovery-3(n+1),calls=discovery+r.certificate+r.fallback)
end
