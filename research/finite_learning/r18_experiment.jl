include("r17_experiment.jl")

# R16 fields enumerate their one-byte representations in order.
index18(x) = Int(reinterpret(UInt8,x))+1

function joint!(C,E,cost)
    for j in eachindex(E), i in eachindex(E)
        C[i,j] = cost(E[i],E[j])
    end
end

function move18(p,E,i)
    i == 1 && return p
    j,h = divrem(i-2,length(E)-1)
    Base.setindex(p,p[j+1]+E[h+2],j+1)
end

slots(p,E) = 1+length(p)*(length(E)-1)
direct18(k,p,rows,E) = [errors(k,move18(p,E,i),rows) for i in 1:slots(p,E)]

# Cache both child outputs and the final prediction across candidates.
function cached18(k,p,rows,E; stop=false,payload=nothing)
    if k != :tree
        cache = map(rows) do ((a,b,c,d),y)
            t = a*b+p[1]
            l,r = k == :shared ? (t,c*d+p[1]) : (t*c+p[2],t*d+p[3])
            (l,r,l*r+p[end],c,d,y)
        end
        S = [count(t->t[3]!=t[6],cache)]
        for j in eachindex(p), h in @view E[2:end]
            e = count(cache) do (l,r,z,c,d,y)
                if j == 1
                    u,v = k == :shared ? (h,h) : (h*c,h*d)
                    return (l+u)*(r+v)+p[end] != y
                end
                z+(j==length(p) ? h : j==2 ? h*r : l*h) != y
            end
            push!(S,e)
            stop && e==0 && break
        end
        isnothing(payload) || (payload[] = sizeof(cache)+sizeof(S))
        return S
    end
    cache = map(rows) do ((a,b,c,d),y)
        l,r = a*b+p[1],c*d+p[2]
        (l,r,l*r+p[3],y)
    end
    S = [count(t->t[3]!=t[4],cache)]
    for j in 1:3, h in @view E[2:end]
        e = count(cache) do (l,r,z,y)
            z+(j==1 ? h*r : j==2 ? l*h : h) != y
        end
        push!(S,e)
        stop && e==0 && break
    end
    isnothing(payload) || (payload[] = sizeof(cache)+sizeof(S))
    S
end

function scores18(k,p,rows,E,mode; payload=nothing)
    k in (:tree,:shared,:rejoin) || throw(ArgumentError("unsupported circuit"))
    mode in (:pair,:independent) || throw(ArgumentError("unknown table"))
    q = length(E)
    S = zeros(Int,slots(p,E))
    root,left,right = ntuple(_->zeros(Int,q),3)
    pair = k != :tree && mode == :pair
    C = pair ? zeros(Int,q,q) : zeros(Int,0,0)
    isnothing(payload) || (payload[] = sum(sizeof,(S,root,left,right,C)))
    for ((a,b,c,d),y) in rows
        t = a*b+p[1]
        l = k == :rejoin ? t*c+p[2] : t
        r = k == :rejoin ? t*d+p[3] : c*d+p[k == :shared ? 1 : 2]
        z = l*r+p[end]
        for i in eachindex(E)
            root[i] = z+E[i] != y
        end
        for i in eachindex(E)
            left[i] = root[index18(E[i]*r)]
            right[i] = root[index18(l*E[i])]
        end
        if pair
            joint!(C,E,(v,w)->root[index18((l+v)*(r+w)-l*r)])
        end
        S[1] += root[1]
        for i in 2:q
            S[end-q+i] += root[i]
            if k == :tree
                S[i] += left[i]
                S[q-1+i] += right[i]
            else
                u,v = i,i
                if k == :rejoin
                    u,v = index18(E[i]*c),index18(E[i]*d)
                    S[q-1+i] += left[i]
                    S[2*(q-1)+i] += right[i]
                end
                S[i] += pair ? C[u,v] : left[u]+right[v]-root[1]
            end
        end
    end
    S
end

# Compare proposals at identical bases along the exact trajectory.
function compare18(io,k,p,rows,E,seed,control)
    m = slots(p,E)-1
    err = errors(k,p,rows)
    for step in 1:div(255,m)
        err == 0 && break
        oracle = direct18(k,p,rows,E)
        best = argmin(oracle)
        for mode in (k == :tree ? (:pair,:cached) : (:pair,:independent,:cached))
            payload = Ref(0)
            S = mode == :cached ? cached18(k,p,rows,E;payload) : scores18(k,p,rows,E,mode;payload)
            mode != :independent && @assert S == oracle
            i = argmin(S)
            println(io,join((length(E),k,seed,control,step,mode,err,best,i,oracle[best],
                             oracle[i],sum(abs,S-oracle),length(S),payload[]),','))
        end
        best == 1 && break
        p,err = move18(p,E,best),oracle[best]
    end
    (;model=p,err)
end

function run18(k,p,rows,E,mode)
    mode in (:cached,:pair) || throw(ArgumentError("exact fits only"))
    err = errors(k,p,rows)
    for _ in 1:div(255,slots(p,E)-1)
        err == 0 && break
        S = mode == :cached ? cached18(k,p,rows,E;stop=true) : scores18(k,p,rows,E,:pair)
        i = argmin(S)
        i == 1 && break
        p,err = move18(p,E,i),S[i]
    end
    (;model=p,err)
end

function measure18(k,p,rows,E,mode)
    mode == :direct && return fit(:coordinate,k,p,rows)
    run18(k,p,rows,E,mode)
end

function pilot18(io)
    open(joinpath(@__DIR__,"results","r18_steps.csv"),"w") do log
        println(log,"q,kind,seed,control,step,mode,before,best,chosen,optimal,after,absolute_error,entries,payload_bytes")
        println(io,"q,kind,seed,control,mode,errors,seconds,allocated")
        for F in (GF2,GF4,GF16), k in (:tree,:shared,:rejoin)
            E = collect(elements(F))
            modes = (:direct,:pair,:cached)
            for seed in 0:10, control in (false,true)
                s = trial(F,k,seed;control)
                target = compare18(seed==0 ? devnull : log,k,s.initial,s.train,E,seed,control)
                for mode in modes
                    t = @timed measure18(k,s.initial,s.train,E,mode)
                    @assert t.value.model == target.model && t.value.err == target.err
                    seed == 0 && continue
                    println(io,join((length(E),k,seed,control,mode,target.err,t.time,t.bytes),','))
                end
            end
            flush(io)
        end
    end
end
