include("r17_experiment.jl")
using Profile
s = trial(GF16,:rejoin,1)
for m in METHODS
    runfit() = fit(m,:rejoin,s.initial,s.train,65)
    runfit()
    println(m)
    @time runfit()
end
Profile.clear()
@profile for _ in 1:15
    fit(:formal,:rejoin,s.initial,s.train,65)
end
Profile.print(format=:flat,mincount=15)
