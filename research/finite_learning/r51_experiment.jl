include("r50_experiment.jl")

# b,c,d are mixed derivatives ij,ik,jk. The normalized triple
# factors into the inner and outer normalized pair labels.
function triple51(r,i,j,k,b,c,d)
    b*r[k+1]==c*r[j+1] ? b*d/r[j+1] : b*c/r[i+1]
end

function retarget51(f,x,A,r,S)
    row = tryrow50(f,x,A,r,S)
    isnothing(row) && return :one
    i = first(S)
    j = findfirst(k->!(k in S),eachindex(A))
    if isnothing(j)
        recover33(f,x,A,r,S;pivot=i,row)
        return :single_full
    end
    row2 = zeros(GF16,length(A))
    row2[i] = row[j]
    for k in eachindex(A)
        (k==i || k==j) && continue
        row2[k] = mixed33(f,x,A,r,j,k)
    end
    trysecond51!(x,A,r,i,j,row,row2) && return :two
    recover33(f,x,A,r,S;pivot=i,row,second=j,row2)
    :double_full
end

function learn51(oracle,n,rng)
    attempts,two,full = Ref(0),Ref(0),Ref(0)
    function retarget(f,x,A,r,S)
        mode = retarget51(f,x,A,r,S)
        attempts[] += mode in (:two,:double_full)
        two[] += mode==:two
        full[] += mode in (:single_full,:double_full)
    end
    result = search33(oracle,n,rng,compare49,retarget)
    (;result...,attempts=attempts[],two=two[],full=full[])
end

function trysecond51!(x,A,r,i,j,row,row2)
    triple = similar(row2)
    for k in eachindex(A)
        (k==i || k==j) && continue
        triple[k] = triple51(r,i,j,k,row[j],row[k],row2[k])
    end
    for u in E24, v in E24
        (iszero(u) || iszero(v)) && continue
        iszero(r[i+1]+v*row[j]) && continue
        iszero(r[j+1]+u*row[j]) && continue
        if all(k->k==i || k==j ||
               !iszero(r[k+1]+u*row[k]+v*row2[k]+u*v*triple[k]),eachindex(A))
            x[A[i]] += u
            x[A[j]] += v
            return true
        end
    end
    false
end
