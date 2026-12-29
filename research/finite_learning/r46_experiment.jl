include("r45_experiment.jl")

function learn46(f,n,rng; attempt=nothing)
    selected = Ref(3)
    fitter(a,b,l,r,probe,extra,rows) =
        fit37(a,b,l,r,probe,target42(l,r,extra,selected[]),rows)
    function proposer(x,y,probe,extra,rows)
        extra==3 && size(x,2)==24 && (selected[] = floor44(probe,n))
        isnothing(attempt) || return attempt(x,y,probe,extra,rows,fitter)
        propose37(x,y,probe,extra,rows;fitter)
    end
    state = discover37(f,n,rng;proposer)
    certificate = Ref(0)
    check(x) = (certificate[]+=1; f(x))
    extension = Xoshiro(rand(copy(rng),UInt64))
    while true
        columns = size(state.x,2)
        discovery = state.discovery
        if !isnothing(state.tree) && certify36(check,state.tree)
            return (;state.tree,columns,discovery,certificate=certificate[],fallback=0,
                    calls=discovery+certificate[])
        end
        if columns==96
            r = learn33(f,n,rng)
            return (;r.tree,columns,discovery,certificate=certificate[],fallback=r.calls,
                    calls=discovery+certificate[]+r.calls)
        end
        state = discover37(f,n,extension;proposer,previous=state)
    end
end
