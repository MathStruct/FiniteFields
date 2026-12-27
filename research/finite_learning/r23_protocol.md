# R23 · Identifiability of the noiseless product tree

Use Stage22.data21(4, seed) throughout. Replay cached R22 models for
2201–2220 at 128 and 2048 rows and check their recorded errors. Compare
fresh seeds 2301–2320 at 3, 4, 8, 128 and 2048 rows, keeping deficient
prefixes. Use the same prefixes for every method. Score exact function
recovery by parameter equality (see vault proof), plus R22 test errors.
Abstain on nonunique linear fits. Enumeration stops at the first consistent
tuple, rejecting each mismatch immediately. Cached search keeps R22's
181 evaluations. Shuffle method order per seed, warm each fit, take median
of five compilation-free times including consistency checks, excluding
data generation and scoring. Report medians across seeds separately per n.

Run from this directory with Julia 1.13.1 (measured on Ryzen 7 7800X3D).

```sh
julia --project=. --check-bounds=yes test_r23.jl
julia --project=. bench_r23.jl > results/r23.csv
python3 summarize_r23.py
```

Saved models have no new timing. NA scores denote abstentions. All sampled
prefixes had rank three. Tests exercise lower ranks separately. See the R23
section of [[Recovering four-input product trees by rank]] in the vault.
