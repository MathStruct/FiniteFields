# R62 bounded lookahead timing

Run from research/finite_learning with Julia 1.13.1 on Linux. The archived
run used a Ryzen 7 7800X3D. Each seed has its own single-threaded Julia
process pinned to a different CPU. Processes share machine resources.

```bash
set -e
julia -t 1 --project=. test_r62.jl
d=$(mktemp -d)
pids=()
for seed in {6001..6006}; do
    taskset -c "$((seed-6001))" julia -t 1 --project=. bench_r62.jl "$seed" >"$d/$seed" &
    pids+=("$!")
done
for pid in "${pids[@]}"; do wait "$pid"; done
for seed in {6001..6006}; do test "$(wc -l <"$d/$seed")" -eq 129; done
{ head -1 "$d/6001"; awk 'FNR>1' "$d"/60*; } >results/r62.csv
```

Reuse measure59 and the R59 warmup (seed 5600, width 128). Each seed
visits widths 256 then 512 and shapes 4/8 then 8/8 within each width
in block one on odd seeds. Reverse both orders on even seeds. Block
two reverses both orders within each seed. Each teacher gets two rounds
per block. Each round runs both evaluators, R58 first when round + seed
is even. Within each evaluator use order61(round+seed) to permute distances
(0,1,2,4). Over four rounds each distance occupies each position once and
each distinct directed neighbor pair occurs once within evaluator groups.

Build the four schedules outside timing. At attachment s emit all remaining
independent pairs needed through attachment s+d, clipped at the end. Use
only original teacher45 inputs. Verify canonical equality, then measure59
as in r59_protocol.md, comparing batches against 8,192 original R58 outputs.
Require exact recovery and matching calls, full rebuilds, tries, hits and
stops across all 32 runs per teacher.

Run python3 analyze_r62.py from this directory. Columns show distances
1, 2 and 4 relative to 0 within evaluator. Divide four-run medians within
each teacher, then report median percentage changes across the six seeds
and count strict speedups in parentheses.
