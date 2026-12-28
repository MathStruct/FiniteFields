include("r25_experiment.jl")

# Leaves first, followed by offsets in level order from the bottom.
teacher26(rng,n) = (randperm(rng,n),rand(rng,E24,n-1))

function eval26((order,p),x)
    v = x[order]
    for (i,c) in enumerate(p)
        push!(v,v[2i-1]*v[2i]+c)
    end
    last(v)
end

function canonical26((order,p),layout=false)
    sets = [[i] for i in order]
    out = Dict{Vector{Int},GF16}()
    for (i,c) in enumerate(p)
        s = sort(vcat(sets[2i-1],sets[2i]))
        push!(sets,s)
        if layout || !iszero(c) || i==length(p)
            out[s] = layout ? zero(GF16) : c
        end
    end
    out
end

function learn26(f,n,rng;limit=1024)
    n>=2 && ispow2(n) || throw(ArgumentError("expected power of two ≥ 2"))
    calls = 0
    for _ in 1:limit
        x = rand(rng,E24[2:end],n)
        y = f(x)
        function probe(i,j=0)
            z = copy(x)
            z[i] += one(GF16)
            j==0 || (z[j] += one(GF16))
            f(z)+y
        end
        d = [probe(i) for i in 1:n]
        calls += n+1
        any(iszero,d) && continue
        color = zeros(GF16,n,n)
        for i in 1:n, j in 1:i-1
            mixed = probe(i,j)+d[i]+d[j]
            color[i,j] = color[j,i] = d[i]*d[j]/mixed
            calls += 1
        end
        return decode26(x,y,d,color),calls
    end
    nothing,calls
end

function decode26(x,y,d,color)
    n = length(x)
    groups = [[i] for i in 1:n]
    raw = copy(x)
    scale = copy(d)
    p = zeros(GF16,n-1)
    active = collect(1:n)
    while length(active)>1
        next = Int[]
        used = falses(length(groups))
        for i in active
            used[i] && continue
            a = first(groups[i])
            j = first(j for j in active if j!=i && !used[j] &&
                all(active) do k
                    k==i || k==j || color[a,first(groups[k])]==color[first(groups[j]),first(groups[k])]
                end)
            used[i] = used[j] = true
            c = color[a,first(groups[j])]
            u,v = c/scale[i],c/scale[j]
            i>n && (p[i-n] = u+raw[i])
            j>n && (p[j-n] = v+raw[j])
            push!(groups,vcat(groups[i],groups[j]))
            push!(raw,u*v)
            push!(scale,scale[i]/v)
            push!(next,length(groups))
        end
        active = next
    end
    p[end] = y+last(raw)
    # Later pairings permute earlier levels. Serialize in final leaf order.
    offsets = Dict(sort(groups[n+i])=>p[i] for i in eachindex(p))
    order = last(groups)
    order, [offsets[sort(order[i:i+w-1])] for w in 2 .^ (1:trailing_zeros(n)) for i in 1:w:n]
end
