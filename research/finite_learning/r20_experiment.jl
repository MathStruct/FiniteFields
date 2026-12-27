include("r18_experiment.jl")

function channel20(z,y,q,ε)
    0 <= ε <= 1 || throw(DomainError(ε))
    z == y ? 1.0-ε : ε/(q-1)
end

# Deterministic factors have one supported output per input pair.
gate20(op,E) = [only(findall(==(op(a,b)),E)) for a in E, b in E]

function table20(E,((a,b,c,d),y),ε,add=gate20(+,E),mul=gate20(*,E))
    l,r = findfirst(==(a*b),E),findfirst(==(c*d),E)
    [channel20(E[add[mul[add[l,i],add[r,j]],k]],y,length(E),ε)
     for i in eachindex(E), j in eachindex(E), k in eachindex(E)]
end

function unit20(p)
    z = sum(p)
    isfinite(z) && z > 0 || throw(DomainError(z,"zero or invalid mass"))
    p ./ z
end

function soft20(logp)
    m = maximum(logp)
    isfinite(m) || throw(DomainError(m,"impossible evidence"))
    unit20(exp.(logp .- m))
end

marg20(p) = hcat(vec(sum(p;dims=(2,3))),vec(sum(p;dims=(1,3))),vec(sum(p;dims=(1,2))))

function exact20(E,rows,ε)
    joint = soft20([sum(log(channel20(predict(:tree,(i,j,k),x),y,length(E),ε))
                        for (x,y) in rows) for i in E, j in E, k in E])
    (;joint,marg=marg20(joint))
end

function forecast20(E,joint,x,ε)
    p = zeros(length(E))
    for I in CartesianIndices(joint)
        z = predict(:tree,ntuple(i -> E[I[i]],3),x)
        for i in eachindex(E)
            p[i] += joint[I]*channel20(z,E[i],length(E),ε)
        end
    end
    p
end

function message20(t,cavity,d)
    p = zeros(size(t,d))
    for I in CartesianIndices(t)
        v = t[I]
        for j in 1:3
            j == d || (v *= cavity[I[j],j])
        end
        p[I[d]] += v
    end
    unit20(p)
end

columns20(logs) = hcat((soft20(c) for c in eachcol(logs))...)

function bp20(E,rows,ε; damping=0.5,cap=100,tol=1e-9,send=message20)
    !isempty(rows) && 0 <= damping < 1 && cap > 0 && tol >= 0 || throw(ArgumentError("invalid BP settings"))
    add,mul = gate20(+,E),gate20(*,E)
    tables = [table20(E,row,ε,add,mul) for row in rows]
    # Tiny collapsed tables allow an exact support check for hard observations.
    support = trues(size(first(tables)))
    if ε == 0 || ε == 1
        for t in tables
            support .&= t .> 0
        end
        any(support) || throw(DomainError(ε,"impossible evidence"))
    end
    q = length(E)
    msgs = [fill(1/q,q,3) for _ in tables]
    function cavities()
        logs = map(m -> log.(m),msgs)
        # Exclude an edge without subtracting -Inf from -Inf.
        total = sum(l -> ifelse.(isfinite.(l),l,0.),logs)
        zeros_in = sum(l -> Int.(isinf.(l)),logs)
        without = [columns20(ifelse.(zeros_in .> isinf.(l),-Inf,
                                      total .- ifelse.(isfinite.(l),l,0.))) for l in logs]
        without, columns20(ifelse.(zeros_in .> 0,-Inf,total))
    end
    residual = Inf
    for iter in 1:cap
        incoming,marg = cavities()
        fresh = [hcat((send(t,c,d) for d in 1:3)...) for (t,c) in zip(tables,incoming)]
        residual = maximum(maximum(abs,a-b) for (a,b) in zip(fresh,msgs))
        if residual <= tol || iter == cap
            # Average local factor beliefs, retaining within-example correlations.
            joint = zeros(q,q,q)
            for (t,c) in zip(tables,incoming)
                joint .+= unit20([t[i,j,k]*c[i,1]*c[j,2]*c[k,3]
                                  for i in 1:q,j in 1:q,k in 1:q])
            end
            joint = unit20(joint .* support)
            return (;joint,marg,iter,residual,ok=residual<=tol)
        end
        for (m,f) in zip(msgs,fresh)
            @. m = damping*m + (1-damping)*f
        end
    end
    error("unreachable")
end

function score20(E,rows,probs)
    hits = brier = 0.
    bins = zeros(10,3)
    for (x,y) in rows
        p = probs(x)
        hit = E[argmax(p)] == y
        hits += hit
        brier += sum(abs2,p .- (E .== y))
        bins[clamp(ceil(Int,10maximum(p)),1,10),:] .+= (1,hit,maximum(p))
    end
    (hits,brier,sum(abs,bins[:,2]-bins[:,3])) ./ length(rows)
end

function compare20(io,F,s,seed,control)
    E = collect(elements(F))
    ε = 0.1
    reference = exact20(E,s.train,ε).joint
    for (name,train) in ((:exact,()->exact20(E,s.train,ε)),
                         (:bp,()->bp20(E,s.train,ε)),
                         (:r17,()->fit(:coordinate,:tree,s.initial,s.train)),
                         (:r18,()->run18(:tree,s.initial,s.train,E,:cached)))
        train()
        timing = @timed train()
        r = timing.value
        stats = name == :bp ? (r.iter,r.residual,r.ok,sum(abs,r.joint-reference)/2) : ("","","","")
        function record(label,f)
            metrics = score20(E,s.test,f)
            println(io,join((length(E),seed,control,label,metrics...,timing.time,timing.bytes,stats...),','))
        end
        if name in (:exact,:bp)
            record(name,x->forecast20(E,r.joint,x,ε))
            point = ntuple(i->E[argmax(view(r.marg,:,i))],3)
        else
            point = r.model
        end
        record(string(name,"_fixed"),x->channel20.(predict(:tree,point,x),E,length(E),ε))
    end
end

function pilot20(io)
    println(io,"q,seed,control,method,accuracy,brier,ece,fit_s,allocated_bytes,iterations,residual,converged,joint_tv")
    for F in (GF2,GF4), seed in SEEDS, control in (false,true)
        compare20(io,F,trial(F,:tree,seed;control),seed,control)
    end
end
