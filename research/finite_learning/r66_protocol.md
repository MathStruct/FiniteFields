# R66 discovery across matched tree shapes

Does the R65 split persist when only part of the tree is balanced?
Run Julia 1.13.1 from this directory. Use R65 seeds 6501–6506 for replay
and 6601–6612 for a separate fresh sample. Retain every outcome.

For each width (512, 768) and seed, take the R65 balanced teacher.
Keep the first L complete levels from the leaves for L in 2 through 8.
The last m = n / 2^L nodes of this prefix are its roots. Fold them in
order from the left, retaining gate offsets by index. The resulting
height in edges is L + m − 1. Level 2 reproduces the quartet spine.
Level 8 reproduces the balanced construction because the last two or
three blocks combine in the same order. No odd carry occurs below level 8.

Run the shared R37/R63 discovery and certification with Xoshiro(seed+10000)
reset for each shape. Replace recovery with a sentinel returning no tree
and zero calls. A missing proposal skips certification, a rejection uses
certificate probes, and a pass must match the teacher canonically.
Count oracle calls independently. Compare the two endpoints against all
corresponding R65 rows. Report fresh counts by width and level and check
whether a seed ever fails after passing as L increases. These are paired
observations. The design varies block size and spine length together.
No timing or fallback cost is measured.

Run with Bash (the seed jobs can run independently).

```bash
set -e
julia --project=. test_r66.jl
d=$(mktemp -d)
for seed in {6501..6506} {6601..6612}; do
    julia -t 1 --project=. bench_r66.jl "$seed" > "$d/$seed"
done
awk 'FNR == 1 && NR > 1 {next} {print}' "$d"/6??? > results/r66.csv
python3 analyze_r66.py
```

Review checks. The R65 archive contains both versions (37 and 63) with
two repetitions each. They share the discovery path, so the replay
deliberately checks both versions. All 48 quartet rows have zero
certificate calls and positive fallback counts. All 48 balanced rows
passed. The analyzer uses that fixed archive as a regression fixture.
