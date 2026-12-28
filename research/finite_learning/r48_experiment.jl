include("r46_experiment.jl")
include("locate47.jl")

# A node ID has immutable probe values and scales for one proposal.
# Rejected fits can be skipped because the probe itself is memoized.
function chooser48(n,defer,silent)
    rejected = falses(2n,2n)
    function choose(ids,fit)
        pending = nothing
        for i in eachindex(ids), j in i+1:length(ids)
            p,q = ids[i],ids[j]
            rejected[p,q] && continue
            if defer && p<=n && q<=n && silent[p] && silent[q]
                isnothing(pending) && (pending = (i,j,zero(GF16),zero(GF16)))
                continue
            end
            pair = fit(i,j)
            if isnothing(pair)
                rejected[p,q] = true
            elseif defer && p<=n && q<=n && silent[p] && silent[q]
                isnothing(pending) && (pending = pair)
            else
                return pair
            end
        end
        pending
    end
    choose
end

function run48(a,seed,defer)
    n = length(a.edges)+1
    trace = Tuple{Int,Int,GF16,GF16}[]
    observe(i,j,u,v) = push!(trace,(i,j,u,v))
    function attempt(x,y,probe,extra,rows,fitter)
        empty!(trace)
        silent = falses(n)
        function tracked(l,r,L,R,get,goal,minrows)
            pair = fitter(l,r,L,R,get,goal,minrows)
            if defer && L && R && !isnothing(pair)
                # A successful fit either saw evidence or exhausted the pool.
                # Stop the replay at the first nonzero so all reads are cached.
                p,q = first(l.rep),first(r.rep)
                if all(k->iszero(get(p,k)) && iszero(get(q,k)),axes(x,2))
                    silent[p] = silent[q] = true
                end
            end
            pair
        end
        propose37(x,y,probe,extra,rows;fitter=tracked,observe,choose=chooser48(n,defer,silent))
    end
    calls = Ref(0)
    r = learn46(x->(calls[]+=1; eval26(a,x)),n,Xoshiro(seed);attempt)
    @assert r.calls==calls[] && canonical26(r.tree)==canonical26(a)
    if iszero(r.fallback)
        kind,step = :exact,0
    else
        kind,step = locate47(a,trace)[1:2]
    end
    (;kind,step,r.columns,r.discovery,r.certificate,r.fallback,r.calls)
end
