# R57 candidate buffer reuse

Run from research/finite_learning with Julia 1.13.1 on Linux. The archived
run used a Ryzen 7 7800X3D. Each seed has its own single-threaded Julia
process pinned to a different CPU. Processes share machine resources.
For a serial replay use julia -t 1 --project=. bench_r57.jl instead.

```bash
set -e
julia -t 1 --project=. test_r57.jl
d=$(mktemp -d)
pids=()
for seed in {5601..5606}; do
    taskset -c "$((seed-5601))" julia -t 1 --project=. bench_r57.jl "$seed" >"$d/$seed" &
    pids+=("$!")
done
for pid in "${pids[@]}"; do wait "$pid"; done
for seed in {5601..5606}; do test "$(wc -l <"$d/$seed")" -eq 25; done
{ head -1 "$d/5601"; awk 'FNR>1' "$d"/56*; } >results/r57.csv
```


Use the R56 teachers and fallback RNG setup. Run all eligible partners
(cap n) in both versions. Warm up on seed 5600 at width 128. Alternate
versions for three rounds per teacher, starting with R54 on odd seeds
and R57 on even seeds. Measure recovery including the oracle, excluding
teacher generation, RNG setup, forced GC, and subsequent verification.
Check canonical recovery and identical calls, rebuilds, attempts and hits
by rank, and early stops. Compare calls and rebuilds to results/r56.csv
where cap equals n for the same teacher and round.

For seconds and cumulative allocated bytes, take each teacher's median
of three per version. Divide R57 by R54 and report 100 times the median
ratio minus 100 within each width. Count strict decreases per teacher.

Run julia -t 1 --project=. profile_r57.jl separately for sampled allocation
sites at width 256. The script attributes unscaled sampled bytes to the
first experiment frame. Rankings can vary with sampling.
