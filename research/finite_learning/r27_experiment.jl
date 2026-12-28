include("r26_experiment.jl")

# Solve a*u + b*v = a*left + b*right across the batch.
# A missing derivative has a zero placeholder and a false validity bit.
function pair27(left,right,leaves,mixed=false)
    u = v = A = B = C = zero(GF16)
    # For one leaf, seed the system with its known zero offset.
    if mixed
        if length(left.order)==1
            A = one(GF16)
        else
            B = one(GF16)
        end
    end
    solved = leaves
    for k in eachindex(left.raw)
        left.valid[k] && right.valid[k] || continue
        a,b = left.d[k],right.d[k]
        c = a*left.raw[k]+b*right.raw[k]
        if solved
            a*u+b*v == c || return nothing
        elseif iszero(A) && iszero(B)
            A,B,C = a,b,c
        else
            det = A*b+B*a
            if !iszero(det)
                u,v = (C*b+B*c)/det,(A*c+C*a)/det
                solved = true
            elseif A*c != C*a || B*c != C*b
                return nothing
            end
        end
    end
    solved ? (u,v) : nothing
end

function learn27(f,n,rng;samples=24)
    n>=2 && ispow2(n) || throw(ArgumentError("expected power of two ≥ 2"))
    samples>0 || throw(ArgumentError("expected positive sample count"))
    calls = samples*(n+1)
    x = rand(rng,E24[2:end],n,samples)
    y = [f(x[:,k]) for k in 1:samples]
    groups = map(1:n) do i
        d = map(1:samples) do k
            z = x[:,k]
            z[i] += one(GF16)
            f(z)+y[k]
        end
        (order=[i],raw=x[i,:],d=d,valid=trues(samples))
    end
    solve27(groups,y,n,samples,calls)
end

function solve27(groups,y,n,samples,calls)
    offsets = Dict{Vector{Int},GF16}()
    while length(groups)>1
        next = similar(groups,0)
        used = falses(length(groups))
        for (i,l) in enumerate(groups)
            used[i] && continue
            for j in i+1:length(groups)
                used[j] && continue
                r = groups[j]
                fit = pair27(l,r,length(groups)==n)
                isnothing(fit) && continue
                u,v = fit
                offsets[sort(l.order)] = u
                offsets[sort(r.order)] = v
                push!(next,merge27(l,r,u,v,samples))
                used[i] = used[j] = true
                break
            end
            used[i] || return nothing,calls
        end
        groups = next
    end
    root = only(groups)
    h = y + root.raw
    allequal(h) || return nothing,calls
    order = root.order
    offsets[sort(order)] = first(h)
    orderp = [offsets[sort(order[i:i+w-1])] for w in 2 .^ (1:trailing_zeros(n)) for i in 1:w:n]
    (order,orderp),calls
end

function merge27(l,r,u,v,samples)
    a,b = l.raw .+ u,r.raw .+ v
    d = zeros(GF16,samples)
    valid = falses(samples)
    for k in 1:samples
        if l.valid[k] && !iszero(b[k])
            d[k] = l.d[k]/b[k]
        elseif r.valid[k] && !iszero(a[k])
            d[k] = r.d[k]/a[k]
        else
            continue
        end
        valid[k] = true
    end
    (order=vcat(l.order,r.order),raw=a.*b,d=d,valid=valid)
end
