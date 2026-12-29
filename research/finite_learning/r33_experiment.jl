include("r29_experiment.jl")

# A record stores output followed by active derivatives.
function record33(f,x,A)
    y = f(x)
    r = GF16[y]
    append33!(f,x,A,r)
end

function append33!(f,x,A,r)
    y = r[1]
    for j in length(r):length(A)
        i = A[j]
        x[i] += one(GF16)
        push!(r,f(x)+y)
        x[i] += one(GF16)
    end
    r
end

function mixed33(f,x,A,r,i,j)
    x[A[i]] += one(GF16)
    x[A[j]] += one(GF16)
    mixed = f(x)+r[1]+r[i+1]+r[j+1]
    x[A[i]] += one(GF16)
    x[A[j]] += one(GF16)
    mixed
end

# Reconstruct the normalized restriction in local leaf order. When S is
# supplied, merge it first so a zero-offset refinement retains its boundary.
function recover33(f,x,A,r,S; pivot=0,row=nothing,second=0,row2=nothing,cache=nothing)
    n = length(A)
    labels = zeros(GF16,n,n)
    for i in 1:n, j in i+1:n
        mixed = if i==pivot
            row[j]
        elseif j==pivot
            row[i]
        elseif i==second
            row2[j]
        elseif j==second
            row2[i]
        elseif cache!==nothing && haskey(cache,i) && !iszero(cache[i][j])
            cache[i][j]
        elseif cache!==nothing && haskey(cache,j) && !iszero(cache[j][i])
            cache[j][i]
        else
            mixed33(f,x,A,r,i,j)
        end
        labels[i,j] = labels[j,i] = r[i+1]*r[j+1]/mixed
    end
    scale = r[2:end]
    raw = x[A]
    shift = zeros(GF16,2n-1)
    edges = Tuple{Int,Int}[]
    # Each surviving row represents its current subtree.
    ids = collect(1:n)
    rows = collect(1:n)
    group = copy(S)
    target = 0
    while length(rows)>1
        if length(group)==1
            target = ids[only(group)]
            empty!(group)
        end
        pool = isempty(group) ? rows : group
        i,j = first((i,j) for i in pool for j in pool if i<j &&
                    all(k->k==i || k==j || labels[i,k]==labels[j,k],rows))
        a,b = ids[i],ids[j]
        c = labels[i,j]
        push!(edges,(a,b))
        shift[a] = c/scale[a]+raw[a]
        shift[b] = c/scale[b]+raw[b]
        push!(scale,scale[a]*scale[b]/c)
        push!(raw,c/last(scale))
        ids[i] = length(raw)
        filter!(!=(j),rows)
        filter!(!=(j),group)
    end
    isempty(group) || (target = length(raw))
    if isempty(S)
        @assert last(scale)==one(GF16) && all(iszero,shift[1:n])
        shift[end] = r[1]+last(raw)
        return Tree29(edges,shift[n+1:end])
    end

    # Change the selected subtree and keep every nonroot value nonzero.
    values = similar(raw)
    function allowed(i,v)
        !iszero(v) && (i<=n || v!=shift[i]) &&
            (i!=target || v!=raw[i]+shift[i])
    end
    values[end] = first(v for v in E24 if allowed(2n-1,v))
    for k in reverse(eachindex(edges))
        a,b = edges[k]
        p = values[n+k]+shift[n+k]
        values[a] = first(v for v in E24 if allowed(a,v) && allowed(b,p/v))
        values[b] = p/values[a]
    end
    x[A] = values[1:n]+shift[1:n]
    nothing
end

"""Exact Las Vegas recovery for a noiseless Tree29 with all offsets nonzero."""
learn33(oracle,n,rng) = search33(oracle,n,rng,(f,x,A,r)->record33(f,x,A))

# compare returns the full record or a prefix ending at a mismatch.
function search33(oracle,n,rng,compare,retarget=recover33)
    n>=2 || throw(ArgumentError("expected at least two inputs"))
    calls = Ref(0)
    f = x->(calls[]+=1; oracle(x))
    x = rand(rng,E24,n)
    A = Int[]
    outside = collect(1:n)
    retargets = pair_calls = 0
    while !isempty(outside)
        r = record33(f,x,A)
        y = copy(x)
        changed = r
        while changed==r
            y[outside] = rand(rng,E24,length(outside))
            changed = compare(f,y,A,r)
        end
        # Bisect prefix lengths with equal and unequal records respectively.
        # No monotonicity needed. Keep x at the equal endpoint.
        high = y
        lo,hi = 0,length(outside)
        while hi-lo>1
            mid = (lo+hi)÷2
            z = copy(x)
            idx = outside[lo+1:mid]
            z[idx] = y[idx]
            t = compare(f,z,A,r)
            if t==r
                x,lo = z,mid
            else
                changed,hi,high = t,mid,z
            end
        end
        if changed[1]==r[1]
            append33!(f,high,A,changed)
            S = findall(changed[2:end].!=r[2:end])
            before = calls[]
            retarget(f,x,A,r,S)
            retargets += 1
            pair_calls += calls[]-before
        end
        push!(A,outside[hi])
        deleteat!(outside,hi)
    end
    tree = recover33(f,x,1:n,record33(f,x,1:n),Int[])
    (;tree,calls=calls[],retargets,pair_calls=pair_calls+binomial(n,2))
end
