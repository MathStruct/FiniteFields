#comparison #characteristic-2

> R55 tries every eligible partner until a move works. Across the 82 archived
> fallbacks this saved 55,200,178 oracle calls compared with stopping at sixteen.

> Julia: [recovery](https://github.com/MathStruct/FiniteFields/blob/dev-danielb/research/finite_learning/r33_experiment.jl), [experiment](https://github.com/MathStruct/FiniteFields/blob/dev-danielb/research/finite_learning/r54_experiment.jl), [tests](https://github.com/MathStruct/FiniteFields/blob/dev-danielb/research/finite_learning/test_r55.jl), [protocol](https://github.com/MathStruct/FiniteFields/blob/dev-danielb/research/finite_learning/r55_protocol.md), [benchmark](https://github.com/MathStruct/FiniteFields/blob/dev-danielb/research/finite_learning/bench_r55.jl), [measurements](https://github.com/MathStruct/FiniteFields/blob/dev-danielb/research/finite_learning/results/r55.csv).

## How far to search

Keep the first pivot, partner order and early rejection from
[[Partial partner rows for product trees]]. Compare its archived limit
of sixteen with 64 and with the leaf count, which covers every eligible
partner. Each run starts from the same teacher and learner seed. A later
success can change the next live point and the subsequent search.

Both new policies recovered all 82 canonical trees and matched external
call counters. The CSV's `base` is R54's fallback call count. Discovery
is excluded from the table. Wins, ties and losses compare calls with R54.

| Budget | Attempts | Early stops | Full rebuilds | Calls | Saved | W/T/L |
|---|---:|---:|---:|---:|---:|---:|
| 16 | 36,156 | 35,393 | 2,076 | 119,624,164 | — | — |
| 64 | 122,039 | 120,109 | 1,519 | 109,904,119 | 8.13% | 64/11/7 |
| All | 295,161 | 290,246 | 17 | 64,423,986 | 46.14% | 72/9/1 |

With all partners available, 470 moves succeeded at ranks 1–16,
567 at 17–64 and 1,510 beyond 64. Pair probes fell from 96,974,893
to 41,792,674. All 40 width-512 cases improved against both caps.
They account for 51,429,409 calls saved over sixteen. The sole loss
against sixteen cost 2,834 calls at width 128 (eight eighths, seed 4605).

## Timing check

One warmed run per cell in seconds for seed 4601 with all paired
attachments, using the protocol above. These samples do not establish
a general runtime advantage.

| Leaves | 16 | 64 | All |
|---:|---:|---:|---:|
| 128 | 0.0067 | 0.0064 | 0.0063 |
| 256 | 0.363 | 0.259 | 0.290 |
| 512 | 7.043 | 6.757 | 2.052 |

At 256 leaves the full search used fewer queries than cap 64 but took
longer. A useful next test would compare runtime and allocations on fresh
seeds at 256 and 512 leaves before changing the default.
