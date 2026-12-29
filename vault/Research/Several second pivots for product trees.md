#algorithm #characteristic-2

> R52 keeps the first leaf fixed and tries up to 16 partners in active order.
> A failed trial leaves the point unchanged, so later trials can reuse its probes.

> Julia: [shared search](https://github.com/MathStruct/FiniteFields/blob/dev-danielb/research/finite_learning/r33_experiment.jl), [experiment](https://github.com/MathStruct/FiniteFields/blob/dev-danielb/research/finite_learning/r52_experiment.jl), [tests](https://github.com/MathStruct/FiniteFields/blob/dev-danielb/research/finite_learning/test_r52.jl), [protocol](https://github.com/MathStruct/FiniteFields/blob/dev-danielb/research/finite_learning/r52_protocol.md), [benchmark](https://github.com/MathStruct/FiniteFields/blob/dev-danielb/research/finite_learning/bench_r52.jl), [measurements](https://github.com/MathStruct/FiniteFields/blob/dev-danielb/research/finite_learning/results/r52.csv), [timings](https://github.com/MathStruct/FiniteFields/blob/dev-danielb/research/finite_learning/results/r52_time.csv).

## Cost of a trial

For the noiseless read-once trees of [[Learning product trees with nonzero offsets]],
start with [[One-row retargeting for product trees]]. If the first pivot
is blocked, try active leaves outside the affected set $S$ in order.
Each trial uses the same 225 candidate changes and liveness test as
[[Two-leaf retargeting for product trees]]. Stop at the first success.
The cap counts partners tried, excluding the fixed first pivot.

With $m$ active leaves and $q$ complete rows, every pair touching one
of those rows has been queried exactly once. Mixed derivatives are
symmetric. A new row therefore costs $m-q-1$ probes, one for each other
uncached leaf. The total after $q$ rows is

$$
\binom{m}{2}-\binom{m-q}{2}.
$$

If the partners or the budget run out, the full rebuild fills in just
the missing pairs. The cache expires at the end of the retarget.
This bounds the probes for one retarget. A different successful move
can change later searches, so whole runs can still cost more.

## Paired replay

The archive contains 82 cases that reached fallback in
[[Growing the sample budget for product trees]]. Each cap starts from
the same random state per teacher. Cap one reproduces R51's calls,
pair probes, retargets, second attempts, successes and full rebuilds.
All 246 recoveries matched the canonical teacher and an external call
counter. Wins, ties and losses compare whole runs with cap one.

| Cap | Calls | Pair probes | Full rebuilds | Wins / ties / losses |
|---:|---:|---:|---:|---:|
| 1 | 124,293,859 | 101,642,697 | 2,413 | — |
| 4 | 122,952,039 | 100,303,797 | 2,297 | 42 / 34 / 6 |
| 16 | 119,794,322 | 97,145,051 | 2,076 | 67 / 8 / 7 |

Cap 16 saved 4,499,537 calls (3.62%) over R51 and 3,157,717 over cap
four. Holding discovery and the 218 other cases fixed projects
122,250,902 calls across 300 cases. Relative to R51 the savings were
5.46% at 128 leaves, 10.82% at 256 and 2.94% at 512.

## Where the successful partners appeared

Use only cap 16 for this breakdown because earlier successes change
which points later need retargeting. The denominator counts partners
actually tested, so later ranks see only cases the earlier ranks missed.

| Rank | Successes | Attempts | Success rate |
|---:|---:|---:|---:|
| 1 | 121 | 2,581 | 4.69% |
| 2–4 | 116 | 7,272 | 1.60% |
| 5–8 | 143 | 9,161 | 1.56% |
| 9–16 | 126 | 17,142 | 0.74% |

The decline is uneven. Rank seven alone succeeded 61 times, compared
with 24 at rank five. The last eight ranks still accounted for 126
of the 506 successful two-leaf moves.

## Timing

Julia 1.13.1 timed the learner including oracle evaluation on the first
three archived 512-leaf cases (two eighths, seeds 4601–4603). After
one cap-16 warmup with 50 full rebuilds, the serial run rotated cap
order across teachers. Summed times were 44.49 seconds at cap one,
43.47 at four and 43.22 at sixteen. One observation per combination
cannot establish a reliable speed advantage. Seed 4601 alone accounts
for 1.16 seconds of the 1.27-second difference between one and sixteen.

Cap 16 is the best of these budgets for aggregate calls. R37 remains
the default. A follow-up could use the cached first row to choose
partners with different normalized pair labels before repeating a
label. Compare that ordering at cap four with both fixed-order budgets
to test whether fewer trials can capture the savings.
