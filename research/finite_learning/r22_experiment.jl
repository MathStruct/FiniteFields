include("r20_experiment.jl")
module Stage22
include("r21_experiment.jl")
end

function branches22(s,x)
    a,b,c,d = x
    v = (a*b,c*d,a*c,b*d)
    ntuple(i -> s.depth==1 ? v[i] : v[i]*x[mod1(i+2,4)],s.width)
end

function root22(v,p)
    z = one(p[end])
    for i in eachindex(v)
        z *= v[i]+p[length(p)==2 ? 1 : i]
    end
    z+p[end]
end
infer22(s,p,x) = root22(branches22(s,x),p)
loss22(s,p,rows) = count(((x,y),)->infer22(s,p,x)!=y,rows)

function grid22(seed,w,d,tied,n)
    E = collect(elements(GF4))
    rng = Xoshiro(seed)
    xs = shuffle!(rng,vec(collect(Iterators.product(E,E,E,E))))
    cfg = (;width=Val(w),depth=d)
    p = ntuple(_->rand(rng,E),tied ? 2 : w+1)
    all = [(x,infer22(cfg,p,x)) for x in xs]
    (;cfg...,teacher=p,all,train=all[1:n],test=all[end-63:end])
end

function sweep22(s,p,E,mode)
    if s.width==Val(2) && s.depth==1
        k = length(p)==2 ? :shared : :tree
        mode==:cached && return cached18(k,p,s.train,E)
        mode==:tables && return scores18(k,p,s.train,E,:pair)
    end
    moves = [move18(p,E,i) for i in 1:slots(p,E)]
    if mode == :direct
        return [loss22(s,a,s.train) for a in moves]
    elseif mode == :cached
        cache = [(branches22(s,x),y) for (x,y) in s.train]
        return [count(((v,y),)->root22(v,a)!=y,cache) for a in moves]
    end
    scores = zeros(Int,length(moves))
    costs = zeros(Int,length(E))
    for (x,y) in s.train
        v = branches22(s,x)
        z = root22(v,p)
        for i in eachindex(E)
            costs[i] = z+E[i]!=y
        end
        for i in eachindex(moves)
            scores[i] += costs[index18(root22(v,moves[i])-z)]
        end
    end
    scores
end

function train22(s,mode,E,plan)
    if mode in (:exact,:bp)
        r = mode==:bp ? bp20(E,s.train,0.1) : exact20(E,s.train,0.1)
        p = map(i->E[i],Tuple(argmax(r.joint)))
        return (p,64,mode==:bp ? r.iter : 1,mode==:exact || r.ok)
    elseif !isnothing(plan)
        r = Stage22.fit21(plan,s.train)
        return (r.model,r.passes,0,true)
    end
    p = zero.(s.teacher)
    err = loss22(s,p,s.train)
    passes = 1
    while err>0 && passes+slots(p,E)-1<=181
        scores = sweep22(s,p,E,mode)
        passes += length(scores)-1
        i = argmin(scores)
        i==1 && break
        p,err = move18(p,E,i),scores[i]
    end
    (p,passes,0,true)
end

function record22(io,key,s,mode,E,plan)
    train22(s,mode,E,plan)
    open("/proc/self/clear_refs","w") do f
        write(f,"5")
    end
    samples = [@timed train22(s,mode,E,plan) for _ in 1:5]
    @assert all(t->t.compile_time==0 && t.value==samples[1].value,samples)
    t = sort!(samples,by=t->t.time)[3]
    rss = parse(Int,match(r"VmHWM:\s+(\d+)",read("/proc/self/status",String))[1])
    p,passes,it,ok = t.value
    a = loss22(s,p,s.train)
    b = loss22(s,p,s.test)
    recovered = loss22(s,p,s.all)==0
    out = similar(E,length(s.test))
    forward!() = map!(row->infer22(s,p,row[1]),out,s.test)
    forward!()
    dt = @elapsed for _ in 1:100
        forward!()
    end
    println(io,join((key...,mode,a,b,length(s.test),recovered,passes,it,ok,
        t.time,t.compile_time,t.bytes,rss,100*length(out)/dt,join(index18.(p),'-')),','))
end

function run22(io)
    println(io,"seed,q,width,depth,tied,n,degree,method,train,test,ntest,recovered,evals,iterations,ok,seconds,compile,allocated,rss_kib,per_sec,model")
    for seed in [0;2201:2220]
        log = seed==0 ? devnull : io
        for w in (2,4), d in (1,2), tied in (false,true), n in (16,128)
            s = grid22(seed,w,d,tied,n)
            modes = [:direct,:cached,:tables]
            w==2 && d==1 && !tied && append!(modes,[:exact,:bp])
            for mode in shuffle!(Xoshiro(seed),modes)
                record22(log,(seed,4,w,d,tied,n,0),s,mode,collect(elements(GF4)),nothing)
            end
        end
        for degree in (1,2,4)
            r = Stage22.data21(degree,seed)
            E = Stage22.E21
            all = [(x,predict(:tree,r.teacher,x)) for x in Iterators.product(E,E,E,E)]
            for n in (128,2048)
                s = (;width=Val(2),depth=1,teacher=r.teacher,train=r.train[1:n],test=r.test,all)
                plans = Dict(Stage22.plans21(seed))
                for mode in shuffle!(Xoshiro(seed),[:direct,:cached,:progressive,:nested])
                    record22(log,(seed,16,2,1,false,n,degree),s,mode,E,mode==:cached ? nothing : plans[mode])
                end
            end
        end
    end
end
