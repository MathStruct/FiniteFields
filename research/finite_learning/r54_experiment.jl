include("r52_experiment.jl")

candidates54(::Nothing,r,row,i,j) =
    [(u,v) for u in E24 for v in E24 if
                 !iszero(u) && !iszero(v) &&
                 !iszero(r[i+1]+v*row[j]) && !iszero(r[j+1]+u*row[j])]

function retarget54(f,x,A,r,S,tries,hits,stops,buffer=nothing,capture=Val(false))
    row = tryrow50(f,x,A,r,S)
    isnothing(row) && return false
    i = first(S)
    cache = Dict(i=>row)
    rank = 0
    for j in eachindex(A)
        j in S && continue
        rank += 1
        tries[rank] += 1
        # A live pair has nonzero mixed derivative, so zero means unknown.
        partial = zeros(GF16,length(A))
        cache[j] = partial
        moves = candidates54(buffer,r,row,i,j)
        for k in eachindex(A)
            (k==i || k==j) && continue
            b = haskey(cache,k) ? cache[k][j] : zero(GF16)
            if iszero(b)
                b = mixed33(f,x,A,r,j,k)
                partial[k] = b
            end
            t = triple51(r,i,j,k,row[j],row[k],b)
            if capture isa Val{true}
                # R58 captures the current value in a fresh immutable binding.
                let value = b
                    filter!(moves) do (u,v)
                        !iszero(r[k+1]+u*row[k]+v*value+u*v*t)
                    end
                end
            else
                filter!(moves) do (u,v)
                    !iszero(r[k+1]+u*row[k]+v*b+u*v*t)
                end
            end
            if isempty(moves)
                stops[] += any(l->l!=i && l!=j &&
                    (!haskey(cache,l) || iszero(cache[l][j])),k+1:length(A))
                break
            end
        end
        if !isempty(moves)
            u,v = first(moves)
            x[A[i]] += u
            x[A[j]] += v
            hits[rank] += 1
            return false
        end
        rank==length(tries) && break
    end
    recover33(f,x,A,r,S;cache)
    true
end

learn54(oracle,n,rng,cap) = search54(oracle,n,rng,cap,nothing)

function search54(oracle,n,rng,cap,buffer,capture=Val(false))
    cap>=1 || throw(ArgumentError("expected a positive pivot budget"))
    tries = zeros(Int,cap)
    hits = zero(tries)
    full,stops = Ref(0),Ref(0)
    function retarget(f,x,A,r,S)
        full[] += retarget54(f,x,A,r,S,tries,hits,stops,buffer,capture)
    end
    result = search33(oracle,n,rng,compare49,retarget)
    (;result...,tries,hits,full=full[],stops=stops[])
end
