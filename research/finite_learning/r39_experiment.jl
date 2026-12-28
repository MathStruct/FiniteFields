include("r37_experiment.jl")

function learn39(f,n,rng,start)
    start in (2,3) || throw(ArgumentError("expected evidence target 2 or 3"))
    (;tree,base,seen,discovery) = discover37(f,n,rng;dense=2,start)
    r = finish34(f,n,rng,tree,certify36)
    skipped = n-count(@view seen[:,3])
    (;r...,discovery,bases=count(base),skipped,calls=discovery+r.certificate+r.fallback)
end
