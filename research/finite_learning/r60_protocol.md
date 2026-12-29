# R60 counterbalanced evaluator timing

Run from research/finite_learning with Julia 1.13.1 on Linux. The archived
run used a Ryzen 7 7800X3D. Each seed has its own single-threaded Julia
process pinned to a different CPU. Processes share machine resources.

```bash
set -e
julia -t 1 --project=. test_r60.jl
d=$(mktemp -d)
pids=()
for seed in {6001..6006}; do
    taskset -c "$((seed-6001))" julia -t 1 --project=. bench_r60.jl "$seed" >"$d/$seed" &
    pids+=("$!")
done
for pid in "${pids[@]}"; do wait "$pid"; done
for seed in {6001..6006}; do test "$(wc -l <"$d/$seed")" -eq 33; done
{ head -1 "$d/6001"; awk 'FNR>1' "$d"/60*; } >results/r60.csv
```

Reuse measure59 and the R59 warmup (seed 5600, width 128). Each seed
visits widths 256 then 512 and shapes 4/8 then 8/8 within each width
in block one on odd seeds. Reverse both orders on even seeds. Block
two reverses both orders within each seed. Each teacher gets two
successive evaluator pairs per block, R58 first then R59 first on odd
seeds and vice versa on even seeds. Recreate identical teachers and
8,192 uniform batch inputs in each block. Timing boundaries, RNGs and
correctness checks follow r59_protocol.md. Compare search counts
across both blocks. Check both compilation columns for zero.

For each teacher divide the four-run median for R59 by that for R58,
separately for batch_seconds, seconds and bytes. Repeat with two-run
medians grouped by shape_pos (first or second within width). Report
median percentage changes across six seeds by width and shape. Count
speedups using strict ratios below one. These are repeated measurements
of 24 teachers. Width and shape orders reverse together, so this does
not isolate interactions with width order.
