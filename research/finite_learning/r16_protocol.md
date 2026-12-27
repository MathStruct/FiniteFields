# R16 · Paired four-input pilot

From this directory, at the experiment revision (parent c083738), use Julia
1.13.1 and the local FiniteFieldArithmetic 0.1.0-dev pinned by the checkout.
The research Project.toml supplies Random, Test and JET. Its Manifest is local.

```sh
julia --project=. -e 'using Pkg; Pkg.instantiate()'
julia --project=. test_r16.jl
julia --project=. bench_r16.jl
julia --project=. r16_experiment.jl > r16.csv
```

Use the package's GF2, GF4 and GF16 nimber types and collect(elements(F))
for uniform draws. Unlike R4's fresh test draws, shuffle the full Cartesian
product once, then take contiguous train/validation/test blocks of sizes
8/4/4, 128/64/64 or 32768/16384/16384. As in R11's mismatch loss count
wrong outputs, here on tuples of four inputs with scalar labels. R11's
activated affine layer has a different parameter space.

Each gate multiplies two inputs and adds a bias. The balanced tree pairs
inputs 1–2 and 3–4. Share the bottom biases in the shared variant. In
rejoin, feed the first gate to both middle gates alongside inputs 3 and 4,
then multiply their outputs and add the last bias. Linear uses four weights
and no intercept. Compare predictions only, even when weights coincide.

For seeds 1 through 10, four UInt64 draws from Xoshiro(seed) seed teacher,
split, initialization and noise streams in that order. Draw independent
uniform biases with replacement. Reject and count each constant full-domain
teacher. The control instead draws independent uniform labels once per input,
without rejection, so accidental fits remain possible. Reuse each trial across
methods. Supply only circuit kind, initial tuple and training rows to learners.
Keep seed and generation code out of the learner interface. This is an
experimental convention, not a secrecy guarantee.

For R17–18 allow one configuration per method, no tuning, 256 full training
scores including initialization and 10 seconds wall time after warmup per
trial, whichever comes first. Charge partial evaluations by example count
against 256 times training size. Include preparation and update costs in
time. Stop on zero training errors or budget, checking time between scores.
Discard unfinished rounds. Retain the first minimum per R15. Reserve validation
for future tuning only. Freeze all choices before scoring test once per fit.
Report held-out exact accuracy, work and elapsed time by field and circuit,
separating controls. R16 audits initialization only.

## Local check, 2026-12-27

JET 0.13.7. Two audit runs produced identical CSVs (240 rows, zero rejected
teachers in this seed range). The test extends the binary linear case to
128 seeds to exercise rejection. On GF16, warmed scoring of 32768 examples
averaged 125–142 microseconds over 100 calls per circuit (32 bytes per
100-call loop). Trial construction took 444–488 microseconds. These are
local observations. The rejoin profile sampled the scoring predicate in
559 of 673 samples through errors. Reproduce from this directory with

```sh
julia --project=. -e 'using Profile; include("bench_r16.jl"); s=trial(GF16,:rejoin,1); Profile.clear(); @profile for i in 1:50 repeat_score(:rejoin,s.initial,s.train) end; Profile.print(format=:flat,mincount=30)'
```
