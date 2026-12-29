# R61 gate order timing

Run from research/finite_learning with Julia 1.13.1 on Linux. The archived
run used a Ryzen 7 7800X3D. Each seed has its own single-threaded Julia
process pinned to a different CPU. Processes share machine resources.

```bash
set -e
julia -t 1 --project=. test_r61.jl
d=$(mktemp -d)
pids=()
for seed in {6001..6006}; do
    taskset -c "$((seed-6001))" julia -t 1 --project=. bench_r61.jl "$seed" >"$d/$seed" &
    pids+=("$!")
done
for pid in "${pids[@]}"; do wait "$pid"; done
for seed in {6001..6006}; do test "$(wc -l <"$d/$seed")" -eq 65; done
{ head -1 "$d/6001"; awk 'FNR>1' "$d"/60*; } >results/r61.csv
```

Reuse measure59 and the R59 warmup (seed 5600, width 128). Each seed
visits widths 256 then 512 and shapes 4/8 then 8/8 within each width
in block one on odd seeds. Reverse both orders on even seeds. Block
two reverses both orders within each seed. Each teacher gets two rounds
per block. Treatments 1–4 are original R58, original R59, height R58,
height R59. Start with 1,2,4,3 and add seed + round modulo four to each
label, wrapping to 1–4. This covers every position once per treatment
and every ordered pair of distinct neighbors once within rounds.

Generate both trees outside the timer. Stable sorting by height moves
independent leaf pairs ahead of the spine. Check canonical equality and
compare all 8,192 outputs to the original R58 oracle on identical inputs.
Follow r59_protocol.md for measurement boundaries and learner RNG. Check
exact recovery and identical calls, full rebuilds, tries, hits and stops
across all 16 runs per teacher.

Run python3 analyze_r61.py to verify the archive and print percentage
changes. Take four-run medians within each teacher and treatment before
dividing, then take the median percentage change across six seeds.
Columns compare height to original for R58 and R59, then R59 to R58
for original and height order. Parentheses count strict speedups.
