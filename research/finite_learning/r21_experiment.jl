include("r16_experiment.jl")
include("FiniteLearning.jl")
include("SubfieldLattice.jl")
using .SubfieldLattice
using FiniteFieldArithmetic: bits, to_static

embed21(::Type{G},x) where G =
    to_static(embed_degree(DynNim(degree(typeof(x)),UInt128(bits(x))),degree(G)))::G

function data21(d,seed)
    rng = Xoshiro(21000+seed)
    p = Tuple(random_over(rng,GF16,d,3))
    while d > 1 && all(x -> x^(2^(d÷2))==x,p)
        p = Tuple(random_over(rng,GF16,d,3))
    end
    s = trial(GF16,:tree,seed)
    label(rows) = [(x,predict(:tree,p,x)) for (x,_) in rows]
    (;teacher=p,train=label(s.train),test=label(s.test))
end

const E21 = collect(elements(GF16))
function plans21(seed)
    a,b = map(F -> embed21.(GF16,collect(elements(F))), (GF2,GF4))
    pool = [zero(GF16);shuffle(Xoshiro(22000+seed),E21[2:end])]
    c,e = pool[1:2],pool[1:4]
    fixed(S) = [(S,180)]
    staged(S,T) = [(S,9),(T,36),(E21,135)]
    [(:direct,fixed(E21)),(:fixed2,fixed(a)),(:fixed4,fixed(b)),
     (:random2,fixed(c)),(:random4,fixed(e)),(:progressive,staged(a,b)),
     (:nested,staged(c,e))]
end

function fit21(plan,rows)
    p = ntuple(_ -> zero(GF16),3)
    err = errors(:tree,p,rows)
    passes = 1
    for (S,budget) in plan
        err == 0 && break
        for _ in 1:budget÷(3*(length(S)-1))
            best,low = p,err
            for j in 1:3, delta in E21
                v = p[j]+delta
                (iszero(delta) || v ∉ S) && continue
                q = Base.setindex(p,v,j)
                e = errors(:tree,q,rows)
                passes += 1
                e == 0 && return (;model=q,err=e,passes)
                if e < low
                    best,low = q,e
                end
            end
            low == err && break
            p,err = best,low
        end
    end
    (;model=p,err,passes)
end

function run21(io)
    println(io,"degree,seed,method,teacher,model,train_errors,test_errors,passes,seconds,alloc_bytes,model_bytes")
    for seed in SEEDS,d in (1,2,4)
        s = data21(d,seed)
        for (name,plan) in plans21(seed)
            t = @timed fit21(plan,s.train)
            r = t.value
            println(io,join((d,seed,name,join(bits.(s.teacher),'-'),join(bits.(r.model),'-'),
                r.err,errors(:tree,r.model,s.test),r.passes,t.time,t.bytes,sizeof(r.model)),','))
        end
    end
end
if abspath(PROGRAM_FILE) == (@__FILE__)
    fit21(first(plans21(0))[2],data21(4,0).train)
    run21(stdout)
end
