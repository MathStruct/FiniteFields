# R24 · Identifiability of an eight-input product tree

For each Julia Xoshiro seed 2401–2500 draw seven independent uniform GF(16)
offsets, then 24 independent examples. Each example uses four products of
two independent uniform field elements. Keep zeros, repeats and deficient
prefixes. The topology and input pairing are known. Labels are noiseless.

Compare linear lifting (abstain unless full rank and consistent) with exact
counting (abstain unless exactly one tree fits) on identical nested prefixes.
Check every returned parameter against the teacher, monotonicity of counts
and agreement at full rank. The vault derives why equality tests the whole
function. Tests include contradictory labels and an impossible lifted model.

From this directory with Julia 1.13.1 run

```sh
julia --project=. --check-bounds=yes test_r24.jl
julia --project=. bench_r24.jl > results/r24.csv
python3 summarize_r24.py
```

Time lifting first, then counting. Warm each fit and take the median of
five compilation-free calls including matrix allocation, excluding data
generation and teacher comparison. Report medians across seeds. An
abstention is timed too. The prefixes within each seed are dependent.
