include("r39_experiment.jl")

function learn40(f,n,rng)
    strong = Set{Int}()
    local_success = false
    function propose(x,y,probe,extra,rows)
        extra==2 || return propose37(x,y,probe,extra,rows)
        audits = Function[]
        function fitter(l,r,ll,lr,p,target,m)
            step = length(audits)+1
            fit = fit37(l,r,ll,lr,p,step in strong ? 3 : target,m)
            if !isnothing(fit)
                push!(audits, ()->fit37(l,r,ll,lr,p,3,m)==fit)
            end
            fit
        end
        while true
            empty!(audits)
            tree = propose37(x,y,probe,extra,rows;fitter)
            if !isnothing(tree)
                local_success = true
                return tree
            end
            length(strong)==4 && return nothing
            # Replaying the same prefix costs no new oracle calls. Earlier
            # audited steps stay fixed since their fits are deterministic.
            bad = findfirst(check->!check(),audits)
            isnothing(bad) && return nothing
            push!(strong,bad)
        end
    end
    (;tree,base,discovery) = discover37(f,n,rng;dense=2,start=2,proposer=propose)
    r = finish34(f,n,rng,tree,certify36)
    (;r...,discovery,bases=count(base),repairs=length(strong),local_success,
      calls=discovery+r.certificate+r.fallback)
end
