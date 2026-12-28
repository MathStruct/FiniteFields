include("r46_experiment.jl")
rows = readlines(joinpath(@__DIR__,"results","r45.csv"))[2:end]
out = Vector{String}(undef,length(rows))
Threads.@threads :dynamic for i in eachindex(rows)
    k,n,seed,_,_,_,baseline,_,_,fallback = parse.(Int,split(rows[i],',')[1:10])
    a = teacher45(Xoshiro(seed),n,k)
    count_calls = Ref(0)
    r = learn46(x->(count_calls[]+=1; eval26(a,x)),n,Xoshiro(seed+10000))
    @assert r.calls==count_calls[]
    exact = canonical26(r.tree)==canonical26(a)
    @assert exact && (r.columns==24)==iszero(fallback)
    @assert r.columns>24 || r.calls==baseline
    @assert r.fallback==0 || r.fallback==fallback
    out[i] = join((k,n,seed,baseline,r.columns,r.discovery,r.certificate,r.fallback,r.calls,exact),',')
end
println("eighths,n,seed,r44,columns,discovery,certificate,fallback,calls,exact")
foreach(println,out)
