include("r49_experiment.jl")

# A nonzero change at any leaf in S revives the incoming derivative.
# Each other active derivative excludes at most one increment.
function tryrow50(f,x,A,r,S)
    i = first(S)
    n = length(A)
    row = zeros(GF16,n)
    forbidden = Set{GF16}()
    for j in eachindex(A)
        i==j && continue
        row[j] = mixed33(f,x,A,r,i,j)
        iszero(row[j]) || push!(forbidden,r[j+1]/row[j])
    end
    for delta in E24
        if !iszero(delta) && !(delta in forbidden)
            x[A[i]] += delta
            return nothing
        end
    end
    row
end

function retarget50(f,x,A,r,S)
    n = length(A)
    i = first(S)
    row = tryrow50(f,x,A,r,S)
    isnothing(row) && return n-1,false
    # The point is unchanged, so reuse all n-1 probes.
    recover33(f,x,A,r,S;pivot=i,row)
    binomial(n,2),true
end

function learn50(oracle,n,rng)
    full = Ref(0)
    function retarget(f,x,A,r,S)
        _,rebuilt = retarget50(f,x,A,r,S)
        full[] += rebuilt
    end
    result = search33(oracle,n,rng,compare49,retarget)
    (;result...,full=full[])
end
