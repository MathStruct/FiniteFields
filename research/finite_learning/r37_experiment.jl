include("r36_experiment.jl")

# A representative leaf and its derivative inside the proposed subtree.
function merge37(l,r,u,v)
    a,b = l.raw .+ u,r.raw .+ v
    rep,scale = copy(l.rep),l.scale .* b
    for k in eachindex(rep)
        if iszero(scale[k])
            rep[k],scale[k] = r.rep[k],r.scale[k]*a[k]
        end
    end
    (;raw=a.*b,rep,scale)
end

# R27 elimination, stopping after enough informative rows beyond the
# unknown offsets. A dependent but nonzero row still counts as evidence.
function fit37(l,r,leafL,leafR,probe,extra,minimum_rows=3)
    u = v = C = zero(GF16)
    A,B = GF16(leafL),GF16(leafR)
    solved = leafL && leafR
    need = extra + !leafL + !leafR
    for k in eachindex(l.raw)
        if !iszero(l.scale[k]) && !iszero(r.scale[k])
            a = probe(l.rep[k],k)/l.scale[k]
            b = probe(r.rep[k],k)/r.scale[k]
            c = a*l.raw[k]+b*r.raw[k]
            need -= !iszero(a) || !iszero(b)
            if solved
                a*u+b*v==c || return nothing
            elseif iszero(A) && iszero(B)
                A,B,C = a,b,c
            else
                det = A*b+B*a
                if !iszero(det)
                    u,v = (C*b+B*c)/det,(A*c+C*a)/det
                    (leafL || !iszero(u)) && (leafR || !iszero(v)) || return nothing
                    solved = true
                elseif A*c!=C*a || B*c!=C*b
                    return nothing
                end
            end
        end
        k>=minimum_rows && solved && need<=0 && return (u,v)
    end
    solved ? (u,v) : nothing
end

function first37(ids,fit)
    for i in eachindex(ids), j in i+1:length(ids)
        pair = fit(i,j)
        isnothing(pair) || return pair
    end
    nothing
end

function propose37(x,y,probe,extra,minimum_rows=3; fitter=fit37, observe=nothing, choose=first37)
    n,m = size(x)
    groups = [(raw=x[i,:],rep=fill(i,m),scale=ones(GF16,m)) for i in 1:n]
    ids = collect(1:n)
    edges = Tuple{Int,Int}[]
    offsets = zeros(GF16,n-1)
    for t in 1:n-1
        function candidate(i,j)
            fit = fitter(groups[i],groups[j],ids[i]<=n,ids[j]<=n,probe,extra,minimum_rows)
            isnothing(fit) ? nothing : (i,j,fit...)
        end
        pair = choose(ids,candidate)
        isnothing(pair) && return nothing
        i,j,u,v = pair
        isnothing(observe) || observe(ids[i],ids[j],u,v)
        push!(edges,(ids[i],ids[j]))
        ids[i]>n && (offsets[ids[i]-n] = u)
        ids[j]>n && (offsets[ids[j]-n] = v)
        parent = merge37(groups[i],groups[j],u,v)
        deleteat!(groups,(i,j))
        deleteat!(ids,(i,j))
        pushfirst!(groups,parent)
        pushfirst!(ids,n+t)
    end
    h = y[1:minimum_rows]+only(groups).raw[1:minimum_rows]
    allequal(h) || return nothing
    offsets[end] = first(h)
    Tree29(edges,offsets)
end

function discover37(f,n,rng; dense=3, start=3, proposer=propose37, last_target=8, previous=nothing)
    n>=2 || throw(ArgumentError("expected at least two inputs"))
    m = isnothing(previous) ? 24 : 2size(previous.x,2)
    x = if isnothing(previous)
        rand(rng,E24[2:end],n,m)
    else
        hcat(previous.x,rand(rng,E24[2:end],n,m÷2))
    end
    y,d = zeros(GF16,m),similar(x)
    seen = falses(n,m)
    base = falses(m)
    calls = Ref(0)
    if !isnothing(previous)
        prefix = 1:(m÷2)
        y[prefix],d[:,prefix] = previous.y,previous.d
        seen[:,prefix],base[prefix] = previous.seen,previous.base
        calls[] = previous.discovery
    end
    function probe(i,k)
        if !seen[i,k]
            if !base[k]
                y[k] = f(x[:,k])
                calls[] += 1
                base[k] = true
            end
            z = x[:,k]
            z[i] += one(GF16)
            d[i,k] = f(z)+y[k]
            calls[] += 1
            seen[i,k] = true
        end
        d[i,k]
    end
    for k in 1:dense, i in 1:n
        probe(i,k)
    end
    tree = nothing
    for extra in start:last_target
        tree = proposer(x,y,probe,extra,start)
        isnothing(tree) || break
    end
    (;tree,x,y,d,seen,base,discovery=calls[])
end

function learn37(f,n,rng,recover=learn33)
    (;tree,base,discovery) = discover37(f,n,rng)
    r = finish34(f,n,rng,tree,certify36,recover)
    (;r...,discovery,bases=count(base),targeted=discovery-3(n+1),calls=discovery+r.certificate+r.fallback)
end
