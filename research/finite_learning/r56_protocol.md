# R56 runtime and allocation validation

Run from research/finite_learning with Julia 1.13.1 on Linux. The archived
run used a Ryzen 7 7800X3D. Each seed has its own single-threaded Julia
process pinned to a different CPU. Processes share machine resources.
For a serial replay use julia -t 1 --project=. bench_r56.jl instead.

```bash
set -e
julia -t 1 --project=. test_r56.jl
d=$(mktemp -d)
pids=()
for seed in {5601..5606}; do
    taskset -c "$((seed-5601))" julia -t 1 --project=. bench_r56.jl "$seed" >"$d/$seed" &
    pids+=("$!")
done
for pid in "${pids[@]}"; do wait "$pid"; done
for seed in {5601..5606}; do test "$(wc -l <"$d/$seed")" -eq 37; done
{ head -1 "$d/5601"; awk 'FNR>1' "$d"/56*; } >results/r56.csv
```

Use R45 teachers with 4 or 8 eighths of the remaining leaves assigned
to pairs (rounded down), at 256 and 512 leaves. Test fallback directly
on every teacher, without selecting cases by discovery outcome. As in
R55, advance Xoshiro(seed+10000) past the initial 24 columns. Warm up on
seed 5600 at width 128 for all caps. For each fresh teacher run three
rounds, rotating the cap order and reversing direction by seed parity.
Cap n covers every eligible partner.

Time learn54 including eval26 and any GC during recovery. Exclude RNG
setup, teacher construction, forced GC before each run, canonical tree
verification and CSV output. Bytes are cumulative Julia allocations,
including reclaimed storage. GC time is part of elapsed time.

Check all 216 rows. Each (width, eighths, seed, cap) must have repetitions
and positions 1 through 3 exactly once each and invariant calls and full
rebuilds. Take the median of each metric over the three runs first.
Report median seconds and decimal GB across teachers, summing calls and
rebuilds once per teacher. For paired changes, divide each teacher's
median by its baseline median, then report 100 times (median ratio minus
one). Count wins by strict improvement on the same teacher.
