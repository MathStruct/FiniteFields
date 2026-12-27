include("r21_experiment.jl")
s = data21(4,0)
for (name,plan) in plans21(0)
    fit21(plan,s.train)
    print(name," ")
    @time fit21(plan,s.train)
end
