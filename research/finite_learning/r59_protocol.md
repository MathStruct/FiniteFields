# R59 teacher workspace

Run from research/finite_learning with Julia 1.13.1 on Linux. The archived
run used a Ryzen 7 7800X3D. Each seed has its own single-threaded Julia
process pinned to a different CPU. Processes share machine resources.
For a serial replay use julia -t 1 --project=. bench_r59.jl instead.

```bash
set -e
julia -t 1 --project=. test_r59.jl
d=$(mktemp -d)
pids=()
for seed in {5601..5606}; do
    taskset -c "$((seed-5601))" julia -t 1 --project=. bench_r59.jl "$seed" >"$d/$seed" &
    pids+=("$!")
done
for pid in "${pids[@]}"; do wait "$pid"; done
for seed in {5601..5606}; do test "$(wc -l <"$d/$seed")" -eq 25; done
{ head -1 "$d/5601"; awk 'FNR>1' "$d"/56*; } >results/r59.csv
```

Both versions run learn58 with all partners and the R56 fallback RNG.
Only the teacher evaluator differs. Warm up both on seed 5600 at width
128. For seeds 5601–5606 cross widths 256 and 512 with attachment
fractions 4/8 and 8/8. Run three pairs per teacher, starting with the
original on odd seeds and reversing order each round.

Each measurement first times 8,192 evaluations on independent uniform
inputs from Xoshiro(seed), with the oracle, inputs and output vector
already allocated. Check every answer against eval26. Then time direct
fallback including construction of a fresh oracle. Exclude forced GC
before each measurement, teacher and RNG preparation, and verification.
Check canonical recovery and agreement on calls, rebuilds, attempts and
hits by rank, and early stops.

Compare calls, full and attempts with results/r58.csv version 58 by
teacher and round. Check both compilation columns for zero. For each
metric divide the R59 three-run median by the corresponding R58 median
per teacher. Report the median ratio within each width as a percent
change and count teachers with ratios below one. Batch time is a separate
workload and cannot be subtracted from the recovery measurement.

Exploratory breakdown after inspecting the timings: repeat the median
ratio calculation within each width and attachment fraction. Each seed
process visits both widths for 4/8 before both widths for 8/8.
