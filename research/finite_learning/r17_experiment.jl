include("r16_experiment.jl")
include("FiniteLearning.jl")
using .FiniteLearning

const METHODS = (:random,:coordinate,:formal,:rda,:mlp)
struct Jet{F,N}
    v::F
    d::NTuple{N,F}
end
Base.:+(x::Jet,y::Jet) = Jet(x.v+y.v,x.d .+ y.d)
Base.:*(x::Jet,y::Jet) = Jet(x.v*y.v,x.v .* y.d .+ y.v .* x.d)

function formal(k,p::NTuple{N,F},x) where {N,F}
    params = ntuple(i -> Jet(p[i],ntuple(j -> i == j ? one(F) : zero(F),Val(N))),Val(N))
    predict(k,params,map(v -> Jet(v,ntuple(_ -> zero(F),Val(N))),x))
end

inputs(rows) = to_bits([x[j] for (x,_) in rows, j in 1:4])
features17(B) = bit_features(B,bit_monomials(size(B,2),1))
elapsed(t) = (time_ns()-t)*1e-9

function bitfit(m,rows,limit,t,rng,F)
    B = inputs(rows)
    Y = to_bits(reshape(last.(rows),:,1))
    if m == :mlp
        model,step!,_ = FiniteLearning.mlp_state(B,Y,rng,8,2,1f-3,512)
        return epochs(model,step!,model -> model(B),Y,limit,t)
    end
    A = features17(B)
    θ = zeros(Bool,size(A,2),size(Y,2))
    δ = zeros(Bool,size(Y,2))
    function sweep!()
        for i in randperm(rng,size(A,1))
            @views rda_step!(θ,A[i,:],Y[i,:],δ)
        end
    end
    epochs(θ,sweep!,θ -> FiniteLearning.gf2_mul(A,θ),Y,limit,t)
end

function epochs(model,step!,decode,Y,limit,t)
    score(p) = count(!,all(decode(p) .== Y,dims=2))
    err = score(model)
    best = deepcopy(model)
    passes = 1
    while err > 0 && passes+2 <= limit && elapsed(t) < 10
        step!()
        passes += 1
        elapsed(t) >= 10 && break
        e = score(model)
        passes += 1
        elapsed(t) >= 10 && break
        if e < err
            best,err = deepcopy(model),e
        end
    end
    (;model=best,err,work=passes*size(Y,1))
end

function fit(m,k,p::NTuple{N,F},rows,limit=256) where {N,F}
    m in METHODS || throw(ArgumentError("unknown method $m"))
    limit >= 1 || throw(ArgumentError("initial scoring requires one pass"))
    t = time_ns()
    rng = Xoshiro(17)
    r = if m in (:mlp,:rda)
        bitfit(m,rows,limit,t,rng,F)
    else
        search17(m,k,p,rows,limit,t,rng)
    end
    (;r...,m,seconds=elapsed(t))
end

function search17(m,k,p::NTuple{N,F},rows,limit,t,rng) where {N,F}
    E = collect(elements(F))
    n = length(rows)
    err = errors(k,p,rows)
    work = n
    moves = m == :coordinate ? N*(length(E)-1) : 1
    while err > 0 && work+n*moves+(m == :formal) <= n*limit && elapsed(t) < 10
        best,low = p,err
        for i in 1:moves
            if m == :coordinate
                j,h = divrem(i-1,length(E)-1)
                candidate = Base.setindex(p,p[j+1]+E[h+2],j+1)
            elseif m == :formal
                x,y = rand(rng,rows)
                z = formal(k,p,x)
                work += 1
                candidate = p .+ (y-z.v) .* z.d
            else
                candidate = ntuple(_ -> rand(rng,E),Val(N))
            end
            e = errors(k,candidate,rows)
            work += n
            elapsed(t) >= 10 && return (;model=p,err,work)
            e == 0 && return (;model=candidate,err=e,work)
            if e < low
                best,low = candidate,e
            end
        end
        m == :coordinate && low == err && break
        p,err = best,low
    end
    (;model=p,err,work)
end

function loss(r,k,rows)
    F = typeof(first(rows)[2])
    if r.m == :mlp
        y = vec(from_bits(r.model(inputs(rows)),F))
    elseif r.m == :rda
        y = bit_predict(features17(inputs(rows)),r.model,F)
    else
        return errors(k,r.model,rows)
    end
    count(y .!= last.(rows))
end

function pilot(io)
    println(io,"q,kind,seed,control,method,train_errors,test_accuracy,examples,seconds")
    for F in (GF2,GF4,GF16), k in KINDS
        warm = trial(F,k,0)
        for m in METHODS
            fit(m,k,warm.initial,warm.train,65)
        end
        for seed in SEEDS, control in (false,true)
            s = trial(F,k,seed;control)
            for m in METHODS
                r = fit(m,k,s.initial,s.train)
                acc = 1-loss(r,k,s.test)/length(s.test)
                println(io,join((length(elements(F)),k,seed,control,m,r.err,acc,r.work,r.seconds),','))
            end
        end
        flush(io)
    end
end
abspath(PROGRAM_FILE) == (@__FILE__) && pilot(stdout)
