include("r24_experiment.jl")
function measure24(f,rows)
    result = f(rows)
    times = [@timed f(rows) for _ in 1:5]
    @assert all(t->t.compile_time==0 && t.value==result,times)
    result,sort([t.time for t in times])[3]
end
function run24()
    println("seed,n,rank,trees,lift_recovered,constrained_recovered,lift_seconds,constrained_seconds")
    for seed in 2401:2500
        p,s = data24(seed)
        lastcount = 16^7
        for n in (6,7,8,9,12,15,16,24)
            rows = s[1:n]
            ((rank,l),lt) = measure24(lifted24,rows)
            ((count,c),ct) = measure24(constrained24,rows)
            @assert 1 <= count <= lastcount
            @assert c == (count==1 ? p : nothing)
            @assert l == (rank==15 ? p : nothing)
            @assert rank<15 || count==1
            lastcount = count
            println(join((seed,n,rank,count,l==p,c==p,lt,ct),','))
        end
    end
end
run24()
