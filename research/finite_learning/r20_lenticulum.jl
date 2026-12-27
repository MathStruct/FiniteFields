# Optional pinned checkout, loaded only by test_r20_lenticulum.jl.
const ROOT20 = realpath(ENV["LENTICULUM_ROOT"])
const REV20 = "9b5ab701538aac874376d5ae7f54cb13f961d1d7"
readchomp(`git -C $ROOT20 rev-parse HEAD`) == REV20 || error("expected Lenticulum $REV20")
push!(LOAD_PATH,joinpath(ROOT20,"lib","Mycelium.jl"))
import Mycelium, LenticulumCore

function lenticulum20(t,cavity,d)
    q = size(t,1)
    f = Mycelium.TableFactor((u=q,v=q,w=q),log.(t))
    inputs = NamedTuple{(:u,:v,:w)}(ntuple(i -> LenticulumCore.CategoricalBelief(cavity[:,i]),3))
    belief,_ = Mycelium.factor_message(f,keys(inputs)[d],nothing,inputs,nothing,(;),(;))
    exp.(belief.logp)
end
