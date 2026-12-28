include("r41_experiment.jl")
println("shape,n,seed,start,proposal,discovery,third,accepted,kind,step,internal")
for line in readlines(joinpath(@__DIR__,"results","r39_first.csv"))[2:end]
    shape,width,id,proposal,calls,third = split(line,',')
    n,seed = parse(Int,width),parse(Int,id)
    a = teacher29(Xoshiro(seed),n,Symbol(shape);nonzero=true)
    for start in 2:3
        r = trace41(a,Xoshiro(seed+10000),start)
        complete = !isnothing(r.tree)
        if start==2
            @assert (complete,r.discovery,r.third)==(parse(Bool,proposal),parse(Int,calls),parse(Int,third))
        end
        @assert (r.kind==:exact)==(complete && canonical26(a)==canonical26(r.tree))
        println(join((shape,n,seed,start,complete,r.discovery,r.third,r.accepted,r.kind,r.step,r.internal),','))
    end
end
