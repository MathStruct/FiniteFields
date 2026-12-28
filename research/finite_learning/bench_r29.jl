include("r29_experiment.jl")
function run29()
    println("shape,nonzero,n,seed,height,points,calls,rejected,checks,returned,function_ok,layout,seconds")
    for n in (32,64,128), shape in (:random,:comb), nonzero in (false,true), seed in 2901:3000
        a = teacher29(Xoshiro(seed),n,shape;nonzero)
        heights = zeros(Int,n)
        for (i,j) in a.edges
            push!(heights,1+max(heights[i],heights[j]))
        end
        trial() = learn29(x->eval26(a,x),n,Xoshiro(seed+10000))
        r = trial()
        t = @timed trial()
        @assert isequal(t.value,r) && t.compile_time==0
        b = r.tree
        returned = !isnothing(b)
        ok = returned && canonical26(a)==canonical26(b)
        layout = returned && canonical26(a,true)==canonical26(b,true)
        println(join((shape,nonzero,n,seed,last(heights),r.points,r.calls,r.rejected,r.checks,returned,ok,layout,t.time),','))
    end
end
run29()
