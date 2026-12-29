include("r58_experiment.jl")

recover63(f,n,rng) = learn58(f,n,rng,n)

"""Targeted discovery and linear certification with all-partner exact recovery."""
learn63(f,n,rng) = learn37(f,n,rng,recover63)
