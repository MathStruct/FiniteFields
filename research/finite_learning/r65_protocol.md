# R65
Compare unchanged R37 and R63 on fresh seeds 6501–6506 at 512 and 768 leaves.
Use R45 all pairs as control, a spine of balanced four-leaf blocks and a
level-wise balanced tree (carry the last odd node). Use R64 warmup, oracle,
learner seeds and checks. Two paired rounds in opposite order per teacher.
Run one Julia single-thread process per seed on cores 0–5.
Report fallback counts, aggregate calls, median across teachers of ratios
of two-run medians (elapsed time and allocated bytes), and wins by cell.
Require exact reconstruction, zero timed compilation, stable counts and
matching discovery/certificate and fallback decisions. No timing threshold.

## Reproduction and interpretation

Here fallback counts mean teachers entering fallback. Quartet and balanced
trees at each width and seed share the leaf permutation, bottom two levels
and offset vector. Treat them as matched observations. The upper wiring
changes while the subtrees of four stay fixed. Report each cell separately.

Run this as a Bash script from research/finite_learning with Julia 1.13.1 on Linux, using
an empty scratch directory and writing the archive after all jobs succeed,

```bash
set -e
julia -t 1 --project=. test_r65.jl
d=$(mktemp -d)
jobs65=()
for seed in {6501..6506}; do
    taskset -c "$((seed-6501))" julia -t 1 --project=. bench_r65.jl "$seed" >"$d/$seed" &
    jobs65+=("$!")
done
for pid in "${jobs65[@]}"; do wait "$pid"; done
awk 'NR==1 || FNR>1' "$d"/650{1..6} >results/r65.csv
python3 analyze_r65.py
```
