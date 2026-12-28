include("r42_experiment.jl")

function floor43(probe,n)
    zeros_seen = sum(iszero(probe(i,k)) for k in 1:3, i in 1:n)
    2zeros_seen > 3n ? 5 : 3
end

function learn43(f,n,rng;selector=floor43)
    selected = Ref(3)
    attempts = Ref(0)
    fitter(a,b,l,r,probe,extra,rows) =
        fit37(a,b,l,r,probe,target42(l,r,extra,selected[]),rows)
    function proposer(x,y,probe,extra,rows)
        attempts[] += 1
        extra==3 && (selected[] = selector(probe,n))
        propose37(x,y,probe,extra,rows;fitter)
    end
    (;tree,discovery) = discover37(f,n,rng;proposer)
    r = finish34(f,n,rng,tree,certify36)
    (;r...,discovery,retries=attempts[]-1,selected=selected[],calls=discovery+r.certificate+r.fallback)
end
