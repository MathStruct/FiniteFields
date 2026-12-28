include("r48_experiment.jl")
println("eighths,n,seed,r46,r46_kind,r46_step,columns,kind,step,discovery,certificate,fallback,calls")
for row in readlines(joinpath(@__DIR__,"results","r46.csv"))[2:end]
    k,n,seed,_,cols,d,c,f,total = parse.(Int,split(row,',')[1:9])
    isempty(ARGS) || seed==parse(Int,only(ARGS)) || continue
    a = teacher45(Xoshiro(seed),n,k)
    b = run48(a,seed+10000,false)
    @assert (b.columns,b.discovery,b.certificate,b.fallback,b.calls)==(cols,d,c,f,total)
    r = run48(a,seed+10000,true)
    println(join((k,n,seed,total,b.kind,b.step,r.columns,r.kind,r.step,r.discovery,r.certificate,r.fallback,r.calls),','))
    flush(stdout)
end
