include("r47_experiment.jl")
println("eighths,n,seed,discovery,kind,step,left,right,internal,rows24,rows48,rows96,rows192,bad24,bad48,bad96,bad192,passes192")
cases = 0
for line in readlines(joinpath(@__DIR__,"results","r46.csv"))[2:end]
    k,n,seed,_,columns,discovery,certificate,fallback = parse.(Int,split(line,',')[1:8])
    fallback==0 && continue
    @assert columns==96 && certificate==0
    b = replay47(k,n,seed)
    @assert b.discovery==discovery
    println(join((k,n,seed,discovery,b.kind,b.step,b.i,b.j,(b.i>n)+(b.j>n),
                  b.rows...,b.bad...,b.passes),','))
    global cases += 1
end
@assert cases==82
