# R39 · Two dense samples

Run julia --project=. test_r39.jl and julia --project=. bench_r39.jl
from research/finite_learning. Pair both arms with results/r37.csv by
shape, width and seed, using R37's teachers, random stream and sizes.
Keep R36 verification and R33 fallback. Count every teacher call.

- Lazy third column (start=3). Prefill two columns and leave R37 fitting
  and three-base root checks intact. Every complete proposal must have
  queried the third base when fitting its first two leaves.
- Lower evidence (start=2). Also lower the minimum scanned columns and
  initial extra evidence target to two. Use the two guaranteed bases for
  root agreement. Increase evidence by one after failed construction,
  up to eight, retaining the cache.

Require canonical recovery. Report wins, ties, losses, fallback frequency,
median totals and the number of unqueried singles in column three.

## Diagnostic replay

For results/r39_first.csv, rerun the start=2 arm in benchmark order.
In a temporary copy of discover37 stop immediately after the first
propose37 call. Record shape, n, seed, !isnothing(tree), calls[] and
count(seen[:,3]). This isolates first-attempt construction from retries.
Use the full benchmark for verification and total calls.

The lazy arm should save exactly the skipped singles on completed
proposals. To exercise a nonzero saving, use five inputs, edges
[(1,2),(3,4),(6,7),(8,5)], all offsets one, and Xoshiro(704) for
discovery. R39 with start=3 used 43 calls versus R37's 44.

## Review

Claude and Gemini flagged the overly strong assumption that column
three always fills. The paired test now checks the call difference
against skipped singles. Both benchmark runs passed Tree29 equality.
Use integer start values 2 or 3. The internal discovery keywords assume
valid column counts and integer thresholds, as supplied by the learners.
