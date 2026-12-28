using FiniteFieldArithmetic, Random
const E24 = collect(elements(GF16))

tree24((a,b,c,d),(u,v,w,r,s,t,h)) = ((a+u)*(b+v)+w)*((c+r)*(d+s)+t)+h

function data24(seed)
    rng = Xoshiro(seed)
    draw() = rand(rng,E24)
    p = ntuple(_->draw(),7)
    rows = map(1:24) do _
        x = ntuple(_->draw()*draw(),4)
        (x,tree24(x,p))
    end
    p,rows
end

# Reduce the augmented matrix in place. Only read solutions at full column rank.
function reduce24!(A)
    m,k = size(A)
    rank = 0
    for j in 1:k-1
        i = rank+1
        while i<=m && iszero(A[i,j])
            i += 1
        end
        i>m && continue
        rank += 1
        scale = inv(A[i,j])
        for h in j:k
            A[i,h],A[rank,h] = A[rank,h],A[i,h]*scale
        end
        for r in 1:m
            r==rank && continue
            f = A[r,j]
            iszero(f) && continue
            for h in j:k
                A[r,h] -= f*A[rank,h]
            end
        end
    end
    rank,all(i->iszero(A[i,k]),rank+1:m)
end

lifted24(rows) = lifted_status24(rows)[1:2]

function lifted_status24(rows)
    A = Matrix{GF16}(undef,length(rows),16)
    for (i,((a,b,c,d),y)) in enumerate(rows)
        j = 0
        for l in (a*b,b,a,one(a)), r in (c*d,d,c,one(c))
            j += 1
            j==1 || (A[i,j-1] = l*r)
        end
        A[i,16] = y-a*b*c*d
    end
    rank,ok = reduce24!(A)
    ok && rank==15 || return (rank,nothing,ok)
    r,s,T,u,v,W,h = map(j->A[j,16],(1,2,3,4,8,12,15))
    p = (u,v,W-u*v,r,s,T-r*s,h-W*T)
    rank,all(((x,y),)->tree24(x,p)==y,rows) ? p : nothing,ok
end

function constrained24(rows)
    A = Matrix{GF16}(undef,length(rows),5)
    count = 0
    candidate = nothing
    for u in E24, v in E24, w in E24
        for (i,((a,b,c,d),y)) in enumerate(rows)
            l = (a+u)*(b+v)+w
            A[i,1],A[i,2],A[i,3],A[i,4],A[i,5] = l*d,l*c,l,one(l),y-l*c*d
        end
        rank,ok = reduce24!(A)
        ok || continue
        count += 16^(4-rank)
        if count==1
            r,s,T,h = ntuple(i->A[i,5],4)
            candidate = (u,v,w,r,s,T-r*s,h)
        end
    end
    count,count==1 ? candidate : nothing
end
