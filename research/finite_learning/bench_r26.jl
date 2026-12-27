include("r26_experiment.jl")
function run26()
    println("n,seed,queries,layout,function_ok,seconds")
    for n in (8,16,32), seed in 2601:2700
        a = teacher26(Xoshiro(seed),n)
        oracle = x->eval26(a,x)
        trial() = learn26(oracle,n,Xoshiro(seed+10000))
        b,k = trial()
        @assert !isnothing(b) && canonical26(a)==canonical26(b)
        times = [@timed trial() for _ in 1:5]
        @assert all(t->t.compile_time==0 && t.value==(b,k),times)
        println(join((n,seed,k,canonical26(a,true)==canonical26(b,true),true,sort([t.time for t in times])[3]),','))
    end
end
run26()
