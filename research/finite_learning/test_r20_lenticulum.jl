using Test
include("r20_experiment.jl")
include("r20_lenticulum.jl")
for F in (GF2,GF4)
    E = collect(elements(F))
    rows = trial(F,:tree,2).train
    for sample in (rows[1:1],rows[1:4]), ε in (0.,0.1)
        ref = bp20(E,sample,ε)
        alt = bp20(E,sample,ε;send=lenticulum20)
        @test alt.marg ≈ ref.marg
        @test alt.joint ≈ ref.joint
        @test alt.ok == ref.ok
    end
end
