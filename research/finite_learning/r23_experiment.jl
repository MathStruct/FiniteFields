include("r22_experiment.jl")

function equation23(((a,b,c,d),y))
    x,h = c*d,a*b
    (x,h,y-x*h)
end

function solve23(rows)
    isempty(rows) && throw(ArgumentError("empty training set"))
    # Subtract the first equation to eliminate the intercept.
    x,h,y = equation23(first(rows))
    a = b = c = zero(x)
    rank = 1
    for row in rows
        i,j,k = equation23(row)
        i,j,k = i-x,j-h,k-y
        if iszero(i) && iszero(j)
            iszero(k) || throw(ArgumentError("conflicting labels"))
        elseif rank == 1
            a,b,c = i,j,k
            rank = 2
        else
            det = a*j-b*i
            if iszero(det)
                a*k == i*c && b*k == j*c || throw(ArgumentError("inconsistent rows"))
                continue
            end
            u,v = (c*j-b*k)/det,(a*k-c*i)/det
            p = (u,v,y-x*u-h*v-u*v)
            errors(:tree,p,rows)==0 || throw(ArgumentError("inconsistent fit"))
            return (3,p)
        end
    end
    (rank,nothing)
end

function enum23(rows,E)
    for p in Iterators.product(E,E,E)
        all(((x,y),)->predict(:tree,p,x)==y,rows) && return p
    end
    throw(ArgumentError("no fit"))
end

function fit23(mode,s,E)
    mode == :linear && return last(solve23(s.train))
    mode == :enum && return enum23(s.train,E)
    first(train22(s,:cached,E,nothing))
end

function run23(io)
    E = Stage22.E21
    old = Dict()
    for line in readlines(joinpath(@__DIR__,"results","r22.csv"))[2:end]
        f = split(line,',')
        f[2]=="16" && f[7]=="4" && f[8]=="cached" || continue
        old[(parse(Int,f[1]),parse(Int,f[6]))] = f
    end
    println(io,"seed,n,rank,method,train_errors,test_errors,recovered,seconds")
    for seed in [2201:2220;2301:2320]
        r = Stage22.data21(4,seed)
        replay = seed < 2300
        for n in (replay ? (128,2048) : (3,4,8,128,2048))
            s = (;width=Val(2),depth=1,teacher=r.teacher,train=r.train[1:n])
            rank = first(solve23(s.train))
            for mode in (replay ? [:saved,:linear] : shuffle(Xoshiro(seed),[:linear,:cached,:enum]))
                dt = "NA"
                if mode == :saved
                    f = old[seed,n]
                    p = Tuple(E[parse.(Int,split(f[21],'-'))])
                    @assert errors(:tree,p,s.train)==parse(Int,f[9])
                    @assert errors(:tree,p,r.test)==parse(Int,f[10])
                else
                    p = fit23(mode,s,E)
                    samples = [@timed fit23(mode,s,E) for _ in 1:5]
                    @assert all(t->t.compile_time==0 && t.value==p,samples)
                    dt = sort([t.time for t in samples])[3]
                end
                scores = isnothing(p) ? ("NA","NA","NA") :
                    (errors(:tree,p,s.train),errors(:tree,p,r.test),p==r.teacher)
                println(io,join((seed,n,rank,mode,scores...,dt),','))
            end
        end
    end
end
