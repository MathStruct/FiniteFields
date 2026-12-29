include("r51_experiment.jl")

function retarget52(f,x,A,r,S,tries,hits,order=nothing)
    row = tryrow50(f,x,A,r,S)
    isnothing(row) && return false
    i = first(S)
    cache = Dict(i=>row)
    rank = 0
    partners = isnothing(order) ? eachindex(A) : order(A,r,S,row)
    for j in partners
        j in S && continue
        rank += 1
        tries[rank] += 1
        row2 = zeros(GF16,length(A))
        for k in eachindex(A)
            k==j && continue
            row2[k] = haskey(cache,k) ? cache[k][j] : mixed33(f,x,A,r,j,k)
        end
        if trysecond51!(x,A,r,i,j,row,row2)
            hits[rank] += 1
            return false
        end
        cache[j] = row2
        rank==length(tries) && break
    end
    recover33(f,x,A,r,S;cache)
    true
end

function learn52(oracle,n,rng,cap;order=nothing)
    cap>=1 || throw(ArgumentError("expected a positive pivot budget"))
    tries = zeros(Int,cap)
    hits = zeros(Int,cap)
    full = Ref(0)
    function retarget(f,x,A,r,S)
        full[] += retarget52(f,x,A,r,S,tries,hits,order)
    end
    result = search33(oracle,n,rng,compare49,retarget)
    (;result...,tries,hits,full=full[])
end
