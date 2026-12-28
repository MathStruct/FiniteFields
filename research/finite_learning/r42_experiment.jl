include("r37_experiment.jl")

target42(l,r,extra,floor) = l && r ? max(extra,floor) : extra

function learn42(f,n,rng,floor)
    attempts = Ref(0)
    fitter(a,b,l,r,probe,extra,rows) =
        fit37(a,b,l,r,probe,target42(l,r,extra,floor),rows)
    function proposer(args...)
        attempts[] += 1
        propose37(args...;fitter)
    end
    (;tree,discovery) = discover37(f,n,rng;proposer)
    r = finish34(f,n,rng,tree,certify36)
    (;r...,discovery,retries=attempts[]-1,calls=discovery+r.certificate+r.fallback)
end
