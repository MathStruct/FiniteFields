using Profile
include("bench_r57.jl")

function profile57()
    a = teacher45(Xoshiro(5601),256,4)
    measure57(learn57,a,256,5601)
    Profile.Allocs.clear()
    Profile.Allocs.@profile sample_rate=0.0002 measure57(learn57,a,256,5601)
    totals = Dict{String,Int}()
    for alloc in Profile.Allocs.fetch().allocs
        for frame in alloc.stacktrace
            file = basename(String(frame.file))
            occursin("_experiment.jl",file) || continue
            key = "$file:$(frame.line)"
            totals[key] = get(totals,key,0)+alloc.size
            break
        end
    end
    for entry in first(sort(collect(totals);by=last,rev=true),10)
        println(entry)
    end
end
profile57()
