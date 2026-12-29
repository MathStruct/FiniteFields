#comparison #characteristic-2

> R63 ran faster and allocated fewer bytes than R37 on all 33 teachers
> needing fallback. The other 21 had identical allocations and a median
> time difference below 0.1%.

> Julia: [protocol](https://github.com/MathStruct/FiniteFields/blob/dev-danielb/research/finite_learning/r64_protocol.md), [benchmark](https://github.com/MathStruct/FiniteFields/blob/dev-danielb/research/finite_learning/bench_r64.jl), [measurements](https://github.com/MathStruct/FiniteFields/blob/dev-danielb/research/finite_learning/results/r64.csv), [analysis](https://github.com/MathStruct/FiniteFields/blob/dev-danielb/research/finite_learning/analyze_r64.py).

## When to choose R63

For noiseless trees with paired side branches, use R63 even with the
local evaluator. The work of testing partner moves paid off on this
sample. Across the 33 teachers needing exact recovery, the median paired
reduction was 48.55% in time and 68.52% in allocated bytes. The smallest
time reduction was 11.97%. When discovery succeeded, both learners took
the same path and the median time change was −0.09%.

Each row covers six teachers from [[Paired attachments in product trees]].
Negative changes favor R63. The 128-leaf half-paired row mixes three
fallbacks with three discovery successes.

| Leaves | Paired fraction | Fallbacks | Time change | Allocated bytes change | Faster |
|---:|---:|---:|---:|---:|---:|
|128|0|0|+2.38%|0%|1/6|
|128|½|3|−12.26%|−26.35%|4/6|
|128|1|6|−45.73%|−68.49%|6/6|
|256|0|0|−0.29%|0%|5/6|
|256|½|6|−60.51%|−67.38%|6/6|
|256|1|6|−31.82%|−72.57%|6/6|
|512|0|0|−0.12%|0%|5/6|
|512|½|6|−66.80%|−43.28%|6/6|
|512|1|6|−57.12%|−75.51%|6/6|

All 432 runs recovered the labelled tree and offsets up to child swaps
and reproduced the archived R63 phase counts. Summing 216 runs per
learner gives 881.20 seconds for R37 and 369.46 for R63, including 4.15
and 1.94 seconds of garbage collection respectively. Julia recorded zero
compilation time. The sums give slow cases more weight than the paired
medians. Six seeds per cell on one machine limit generalization.

## What the timer includes

We repeated [[Combining targeted discovery and exact recovery]] on the
same 54 teachers. Each learner starts with a fresh random stream at the
teacher seed plus 10,000. The clock includes discovery, certification,
any fallback and every evaluation by the original `eval26`. It excludes
teacher construction, random stream and closure setup, explicit garbage
collection before the run and the final check against the teacher.

Each seed from 6301 through 6306 ran in its own single-threaded Julia 1.13.1
process on a separate CPU of an AMD Ryzen 7 7800X3D. Processes ran
concurrently. Both learners warmed up with and without fallback. We
alternated which learner ran first across four pairs per teacher and
reversed the starting order on adjacent seeds.

For each pair we divide R63's measurement by R37's. We take the median
of four ratios for each teacher, then the median across teachers in
each group. A win means the teacher's median ratio is below one.
The allocation metric counts all bytes allocated during the call, including
temporary evaluation arrays. It cannot tell us how much memory must be
resident at once.
