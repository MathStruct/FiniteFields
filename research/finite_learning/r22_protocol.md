# R22 · Scaling decision

## Decision rule fixed before held-out runs

Use seeds 2201–2220 as paired units. No tuning. Compare exact change tables
against both direct and cached coordinate search on the GF(4) grid. Compare
R20 joint MAP (exact and loopy separately) on the ordinary GF(4) tree
against both searches and each other. Compare R21 progressive against
direct, cached and nested random on GF(16). Require a win against every
listed comparator on the method's panel, averaging cells equally per seed.

Advance for a lower 95% paired bootstrap bound of at least two percentage
points less test error with at most twice the fit time, or at least 1.25×
speed with at most one point more error. Apply bounds to both conditions.
Use geometric means for speed ratios. Require numerical convergence on
at least 95% of fits. Intervals are exploratory, not simultaneous.
Only winners proceed to held-out cellular automaton trajectories vs lookup.

Grid crosses two or four product branches, one or two preprocessing
multiplications per branch, separate or tied branch biases and 16 or 128
training examples. GF(16) uses the ordinary tree with 128 or 2048 examples
and all three R21 teacher strata. Use the same zero start and at most
180 candidate scores for coordinate methods. R20 retains its own budget.

## Reproduction and measurements

From research/finite_learning on Linux with Julia 1.13.1 and Python with NumPy

```sh
julia --project=. --check-bounds=yes test_r22.jl
julia --project=. bench_r22.jl > results/r22.csv
python3 summarize_r22.py > results/r22_intervals.txt
```

The last command also produces results/r22_cells.csv. Each cell has 20
seeds. The script checks paired model identity and resamples entire seeds
10,000 times with replacement (NumPy seed 22, percentile endpoints).
Interval triples are estimate, low, high for test error reduction in
percentage points and comparator time divided by candidate time.

For GF(4), shuffle all quadruples (a,b,c,d), train on a prefix and test
on the last 64. Use the first two or all four of ab, cd, ac, bd. At depth
two multiply each again by c, d, a, b respectively. Add a uniform bias
per branch or one shared bias, multiply the results and add a final
uniform bias. Retain constant teachers. Depth counts preprocessing only.
The two-branch shallow circuit uses R18's specialized cached and pullback
routines. Other cached fits reuse branch values, and the general table
implementation recomputes each changed root and looks up its mismatch
by output difference. This includes all effects of a tied move but lacks
the specialized reuse. Width also changes the product and parameter count.
This small grid cannot establish asymptotic scaling.

R20 freezes the first joint posterior maximum under its 0.1 noise model,
including for approximate belief propagation (BP). For GF(16) use R21
data, disjoint test set of 16,384 and plans unchanged, with R18 cached
search added. Recovery checks every input including the unused rows.
Model entries are one-based element indices. Train and test are mismatch
counts. Zero training error is the common convergence measure. The ok
flag checks BP's residual criterion and otherwise indicates completion.
Evaluations count initial and candidate scores excluding repeated base
scores, or 64 joint states for R20, whose BP iteration count is separate.
Full sweeps can do more work than R21's early perfect-score exit.

On a Ryzen 7 7800X3D, discard seed zero, warm each fit, shuffle method
order by seed and take the median of five wall times. All repeats agreed
and reported zero compilation time. Allocations are bytes for that fit.
Reset Linux VmHWM before each five-fit group and read peak process RSS
afterwards. This includes Julia, code and retained heap, so small workspace
differences cannot be inferred. Throughput times 100 warmed passes over
test inputs into a preallocated buffer, excluding fitting and scoring.
Cell summaries report means except maximum RSS. An initial instrumentation
run used single timings and generic sweeps. The published run uses the
specialized routines and repetitions above with the same decision rule.

## Decision

Keep cached search as the speed baseline. No challenger qualifies for
cellular automaton transfer. All 1,520 fits are retained, including local
minima. The key paired comparisons are below.

| candidate vs comparator | error reduction (95% interval) | speed ratio (95% interval) |
|---|---:|---:|
| tables vs direct | 0 [0, 0] | 1.48 [1.47, 1.49] |
| tables vs cached | 0 [0, 0] | 0.677 [0.672, 0.682] |
| exact vs cached | 39.22 [27.27, 50.74] | 0.029 [0.026, 0.031] |
| BP vs cached | 37.73 [26.09, 48.79] | 0.00030 [0.00030, 0.00040] |
| progressive vs direct | 1.21 [−2.02, 4.58] | 1.70 [1.42, 2.03] |
| progressive vs cached | 1.21 [−2.02, 4.58] | 0.240 [0.199, 0.280] |
| progressive vs nested random | 13.70 [6.43, 21.89] | 2.25 [1.81, 2.80] |

The table and coordinate fits agreed on all 320 grid models. At 128
examples, cached shallow untied training rose from 1.79 to 14.06 µs
when width doubled, with recovery falling from 45% to 25%. Deepening
the narrow circuit instead cost 3.79 µs, or 2.01 µs with sharing.
Exact enumeration recovered 40/40 trees but exceeded the time allowance.
BP converged numerically on all 40 yet missed 38/64 test labels for
seed 2203 with 16 examples. Progressive recovered 45/120 functions.
For full-degree GF(16) teachers even increasing training size sixteenfold
left cached recovery at zero, with test error above 92% at both sizes.
