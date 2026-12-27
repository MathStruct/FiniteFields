using FiniteFieldArithmetic, Random

const KINDS = (:tree,:shared,:rejoin,:linear)
const SEEDS = 1:10

function width(kind)
    kind == :tree && return 3
    kind == :shared && return 2
    kind in (:rejoin,:linear) && return 4
    throw(ArgumentError("unknown circuit $kind"))
end

function predict(kind, p, (a,b,c,d))
    kind == :linear && return a*p[1]+b*p[2]+c*p[3]+d*p[4]
    t = a*b+p[1]
    kind == :tree && return t*(c*d+p[2])+p[3]
    kind == :shared && return t*(c*d+p[1])+p[2]
    kind == :rejoin && return (t*c+p[2])*(t*d+p[3])+p[4]
    throw(ArgumentError("unknown circuit $kind"))
end

function errors(kind, p, batch)
    length(p) == width(kind) || throw(DimensionMismatch("wrong parameter count"))
    count(((x,y),) -> predict(kind,p,x) != y, batch)
end

"One paired data set. Give learners only kind, initial and train."
function trial(F, kind, seed; control=false)
    F in (GF2,GF4,GF16) || throw(ArgumentError("unsupported field"))
    n = width(kind)
    E = collect(elements(F))
    teacher, split, start, noise = map(Xoshiro,rand(Xoshiro(seed),UInt64,4))
    xs = vec(collect(Iterators.product(E,E,E,E)))
    shuffle!(split,xs)
    initial = ntuple(_ -> rand(start,E),n)
    rejected = 0
    ys = similar(E,length(xs))
    if control
        rand!(noise,ys,E)
    else
        while true
            p = ntuple(_ -> rand(teacher,E),n)
            map!(x -> predict(kind,p,x),ys,xs)
            !allequal(ys) && break
            rejected += 1
        end
    end
    data = collect(zip(xs,ys))
    m = length(data) ÷ 4
    (; initial,rejected,train=data[1:2m],validation=data[2m+1:3m],test=data[3m+1:end])
end

function audit(io)
    println(io,"q,kind,seed,control,rejected,train_size,initial_train_errors")
    for F in (GF2,GF4,GF16), kind in KINDS, seed in SEEDS, control in (false,true)
        s = trial(F,kind,seed;control)
        println(io,join((length(elements(F)),kind,seed,control,s.rejected,length(s.train),
                         errors(kind,s.initial,s.train)),','))
    end
end

abspath(PROGRAM_FILE) == (@__FILE__) && audit(stdout)
