# R13: exact version spaces on GF(16), using both R10 setup A teachers.
include("r6_experiment.jl")
const policies = (:random, :fresh, :adaptive, :control)

function hypotheses(X::Vector{F}, kind) where F
    q = length(X)
    @assert q == 16
    mob = kind == :mobius
    m = mob ? (q-1)*q^2 : (q-1)^2*q^3
    labels = Matrix{UInt8}(undef,m,q)
    ds = Int[]
    sizehint!(ds,m)
    function record(p,qpoly)
        push!(ds,foldl(lcm,element_degree.(tuple(p...,qpoly...))))
        for (i,x) in enumerate(X)
            den = evalpoly(x,qpoly)
            y = iszero(den) ? (mob ? p[2] : zero(F)) : evalpoly(x,p)/den
            labels[length(ds),i] = bits(y)
        end
    end
    if mob
        for a in X[2:end], b in X, c in X
            record((a+b*c,c),(b,one(F)))
        end
    else
        for a in X[2:end], b in X, c in X, u in X, v in X
            # P + aQ = s*x + t. Reject zero remainder or a shared root.
            s,t = b+a*v,c+a*u
            iszero(t*t + v*t*s + u*s*s) && continue
            record((c,b,a),(u,v,one(F)))
        end
    end
    @assert length(ds) == m
    (;labels,ds)
end

function disagreement(labels,ids,i)
    counts = zeros(Int,16)
    for j in ids
        counts[1+labels[j,i]] += 1
    end
    return length(ids)^2 - sum(abs2,counts)
end

function choose(policy,available,seen,divs,X,B,ids)
    policy == :random && return first(available)
    base = [orbit_mass(X[seen],d) for d in divs]
    return argmax(available) do i
        gain = 0
        full = repeats = 0
        for (j,d) in enumerate(divs)
            delta = orbit_mass(X[[seen;i]],d) - base[j]
            gain += delta
            full += delta*d == degree(eltype(X))
            repeats += iszero(delta)
        end
        policy == :control && return (repeats,full,gain)
        score = policy == :adaptive ? disagreement(B.labels,ids,i) : 0
        (score,full,gain)
    end
end

function teacher(X,kind,d,seed)
    F = eltype(X)
    rng = Xoshiro(100000*degree(F)+1000*d+seed)
    a = parameters(rng,F,d,kind)
    P,Q = if kind == :mobius
        _,p,q = mobius(a...)
        p,q
    else
        FieldPoly(collect(a[1:3])),FieldPoly([a[4],a[5],one(F)])
    end
    h = foldl(lcm,element_degree.([P.coeffs;Q.coeffs]))
    network.(kind,Ref(a),X), iszero.(Q.(X)), h
end

function decode13(kind,xs,ys,divs)
    r = kind == :mobius ? 1 : 2
    for d in divs
        fit = rational_solve(xs,ys,d,r,r)
        isnothing(fit) && continue
        (;P,Q) = fit
        degree(Q) == r || continue
        kind == :quadratic && degree(P) != r && continue
        all(i -> predict_fraction(kind,P,Q,xs[i]) == ys[i],eachindex(xs)) || continue
        h = foldl(lcm,element_degree.([P.coeffs;Q.coeffs]))
        h in divs || continue
        return (;P,Q,h,cert=fit.certified,scope=d)
    end
    nothing
end

function trial13(X,B,kind,d,seed,policy,known,budget)
    Y,poles,h = teacher(X,kind,d,seed)
    n = degree(eltype(X))
    available = randperm(Xoshiro(1000*seed+n),length(X))
    seen = Int[]
    rows = NamedTuple[]
    ids = known ? findall(==(h),B.ds) : collect(eachindex(B.ds))
    divs = known ? [h] : SubfieldLattice.divisors_of(n)
    for m in 1:budget
        start = time_ns()
        i = choose(policy,available,seen,divs,X,B,ids)
        deleteat!(available,findfirst(==(i),available))
        push!(seen,i)
        filter!(j -> B.labels[j,i] == bits(Y[i]),ids)
        divs = sort!(unique(B.ds[j] for j in ids))
        @assert !isempty(divs)
        fit = decode13(kind,X[seen],Y[seen],divs)
        us = (time_ns()-start)/1000
        errors = isnothing(fit) ? nothing : [predict_fraction(kind,fit.P,fit.Q,x) != y for (x,y) in zip(X,Y)]
        exact = !isnothing(errors) && !any(errors)
        if length(ids) == 1
            @assert B.labels[only(ids),:] == bits.(Y) && only(divs) == h
            @assert isnothing(fit) || exact
        end
        degree_ok = !isnothing(fit) && fit.h == h
        mass = orbit_mass(X[filter(j -> !poles[j],seen)],h)
        push!(rows,(;n,kind,d,h,seed,policy,known,m,input=i-1,survivors=length(ids),
            candidates=join(divs,"|"),unique_fit=length(ids)==1,exact,degree_ok,mass,
            scope=isnothing(fit) ? 0 : fit.scope,cert=!isnothing(fit) && fit.cert,
            pole_errors=isnothing(errors) ? missing : count(errors .& poles),
            regular_errors=isnothing(errors) ? missing : count(errors .& .!poles),us))
    end
    rows
end

function run13()
    trials = Vector{NamedTuple}[]
    X = field_elements(nim_field(4))
    open(joinpath(@__DIR__,"results","r13.csv"),"w") do io
        for kind in (:mobius,:quadratic)
            B = hypotheses(X,kind)
            for policy in policies
                trial13(X,B,kind,1,0,policy,false,2)
            end
            for d in (1,2,4), seed in 1:10, known in (true,false), policy in policies
                rows = trial13(X,B,kind,d,seed,policy,known,10)
                push!(trials,rows)
                for row in rows
                    position(io)==0 && println(io,join(keys(row),","))
                    println(io,join(values(row),","))
                end
            end
        end
    end
    summary13(trials)
end

function summary13(trials)
    open(joinpath(@__DIR__,"results","r13_summary.md"),"w") do io
        println(io,"# R13 • Paired recovery on GF(16)\n")
        println(io,"Each row pools 30 targets. Counts give exact R9 predictions at each budget.")
        println(io,"Means give labels to first exact prediction and first singleton version space.")
        println(io,"Time is median total online milliseconds over ten queries. See [protocol](../r13_protocol.md).\n")
        println(io,"| Family | Known | Policy | Exact counts at 1 … 10 | First exact | Singleton | ms |")
        println(io,"|---|---|---|---|---:|---:|---:|")
        for kind in (:mobius,:quadratic), known in (true,false), policy in policies
            group = filter(trials) do t
                r = first(t)
                (r.kind,r.known,r.policy) == (kind,known,policy)
            end
            rates = [count(t -> t[m].exact,group) for m in 1:10]
            firsthit(f) = round(mean(something(findfirst(f,t),11) for t in group);digits=2)
            ms = round(median([sum(r.us for r in t) for t in group])/1000;digits=3)
            println(io,"| $kind | $known | $policy | ",join(rates," "), " | ",
                firsthit(r -> r.exact)," | ",firsthit(r -> r.unique_fit)," | $ms |")
        end
    end
end

abspath(PROGRAM_FILE) == (@__FILE__) && run13()
