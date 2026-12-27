# R25 · Hidden balanced tree recovery

For each Xoshiro seed 2501–2600 draw a uniform canonical layout, seven
uniform GF(16) offsets in R24 order, then 32 independent rows of eight
uniform field elements with noiseless labels. Retain zeros and repeats.
Use identical nested prefixes for known-layout lifting and blind search.
Only raw rows and labels enter the search. Keep the balanced shape,
field and gate family fixed. See the R25 section of the vault note
"Recovering hidden product tree layouts" for certification and abstentions.

From this directory run

```sh
julia --project=. --check-bounds=yes test_r24.jl
julia --project=. --check-bounds=yes test_r25.jl
julia --project=. bench_r25.jl > results/r25.csv
python3 summarize_r25.py
```

Teacher IDs index trees25 from one. The unresolved column counts consistent
deficient layouts. Fits and functions count verified full-rank solutions
and their distinct signatures only. Check teacher membership against the
known-layout baseline. Time the warmed search including allocation and
all abstentions, excluding layout generation, signature scoring and data
generation. Take the median of five compilation-free calls per prefix,
then the median across seeds. Prefixes within a seed are dependent.
