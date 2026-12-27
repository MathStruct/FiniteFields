include("r28_experiment.jl")
function run28()
    println("n,seed,start,limit,points,calls,rejected,checks,returned,function_ok,layout,seconds")
    for n in (128,256,512), seed in 2801:2900
        a = teacher26(Xoshiro(seed),n)
        for (lo,hi) in ((2,24),(8,8),(12,12),(16,16),(24,24))
            trial() = learn28(x->eval26(a,x),n,Xoshiro(seed+10000);start=lo,limit=hi)
            r = trial()
            t = @timed trial()
            @assert t.value==r && t.compile_time==0
            b = r.tree
            returned = !isnothing(b)
            ok = returned && canonical26(a)==canonical26(b)
            layout = returned && canonical26(a,true)==canonical26(b,true)
            println(join((n,seed,lo,hi,r.points,r.calls,r.rejected,r.checks,returned,ok,layout,t.time),','))
        end
    end
end
run28()
