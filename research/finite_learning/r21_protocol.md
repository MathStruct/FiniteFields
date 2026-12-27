# R21 · Progressive subfield training

Fixed before running. Use R16 tree inputs in GF(16), seeds 1–10, half for training
and a quarter for testing. Leave validation untouched. Draw three biases with R5
random_over, rejecting tuples contained in the next smaller field to separate
teacher strata. Start all methods at zero. Keep computation in GF(16) throughout.

Use R17 steepest single-coordinate search, first strict improvement among tied
best scores in coordinate then additive-offset rank order. Allow 180 candidate
passes plus initial scoring. Fixed GF(2), GF(4), direct GF(16) and fixed random
subsets of size 2 and 4 get the entire cap. Progressive and nested random
schedules spend 9, 36 and 135 passes at sizes 2, 4 and 16. Random sets include
zero for a common start and use one shuffled nonzero prefix per seed.
Stop on interpolation. On a plateau skip redundant sweeps, forfeiting unused
stage budget. No restarts. Compare mean test accuracy across all 30 cases.
Follow up with adaptive promotion and compression if progressive beats direct
and random progression in accuracy or ties both with fewer evaluations.

## Results

From this directory with Julia 1.13.1 run

```sh
julia --project=. --check-bounds=yes test_r21.jl
julia --project=. bench_r21.jl
julia --project=. r21_experiment.jl > results/r21.csv
```

Mean held-out accuracy (%) by smallest teacher field and overall, perfect
test sets out of 30, mean passes and mean milliseconds per fit from
[210 paired rows](results/r21.csv). One pass scores 32,768 examples.
Accuracy is 1 minus test_errors / 16,384. Timing excludes data generation,
plan construction and testing, with a separate seed for warm-up.

| Method | GF(2) | GF(4) | GF(16) | All | Perfect | Passes | ms |
|---|---:|---:|---:|---:|---:|---:|---:|
| Direct |64.860|47.315|29.682|47.286|12|93.37|11.55|
| Progressive |64.860|47.340|18.694|43.631|11|66.57|8.24|
| Nested random |64.333|26.979|8.837|33.383|8|78.53|9.71|
| Fixed 2 |64.860|8.652|6.204|26.572|6|6.87|0.85|
| Fixed 4 |64.860|47.315|6.208|39.461|10|17.97|2.23|
| Random 2 |36.837|8.016|6.268|17.041|3|7.10|0.88|
| Random 4 |36.779|8.672|7.442|17.631|3|23.20|2.86|

Progression saved 29% of passes versus direct training but lost 3.65 percentage
points overall, concentrated in full-field teachers. It beat nested random
subsets. The accuracy criterion failed, so adaptive promotion and compression
were skipped. Ten seeds per stratum and one circuit limit generalization.

Every frozen bias tuple occupied 3 bytes by sizeof, including fixed small
fields. This excludes the common circuit and training-only candidate sets.
Timed fits allocated 32 bytes each in the recorded run. A repeat matched
all models, errors and pass counts. Tests exhaust both adjacent embeddings
for addition, multiplication, constants and tree predictions, including
unchanged predictions over all GF(16) inputs before the next update.
