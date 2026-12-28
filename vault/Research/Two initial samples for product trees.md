#algorithm #example #characteristic-2

> Deferring the third sample tied R37 in all 100 paired trials.
> Lowering the evidence threshold saved calls in ten trials at 32
> inputs. Every larger tree required a retry.

> Julia: [learner](https://github.com/MathStruct/FiniteFields/blob/dev-danielb/research/finite_learning/r39_experiment.jl), [tests](https://github.com/MathStruct/FiniteFields/blob/dev-danielb/research/finite_learning/test_r39.jl), [protocol](https://github.com/MathStruct/FiniteFields/blob/dev-danielb/research/finite_learning/r39_protocol.md), [results](https://github.com/MathStruct/FiniteFields/blob/dev-danielb/research/finite_learning/results/r39.csv), [first attempts](https://github.com/MathStruct/FiniteFields/blob/dev-danielb/research/finite_learning/results/r39_first.csv), [R37](https://github.com/MathStruct/FiniteFields/blob/dev-danielb/research/finite_learning/results/r37.csv).

## What changes when the third sample becomes optional?

Use the noiseless GF(16) trees and cached probes of [[Targeted sampling for product trees]].
Each full column costs one base and $n$ single-coordinate calls.
Both R39 variants prefill two columns. Both retain R36 verification
and R33 fallback, so the discovery heuristic cannot accept a tree
on its own. We use R37 as the baseline to isolate discovery from
[[Reusing discovery observations for product trees]].

With **start = 3**, fitting still scans at least three rows on success.
The first successful merge pairs two leaves whose scales are one,
so the third base is available for the three-base root check.
For a completed proposal the only savings are unqueried singles in
column three. All other probes and comparisons follow the same order
as R37 after removing prefetched calls. A zero representative scale
can skip a single. The protocol gives a five-leaf example.

With **start = 2**, a pair can pass after two informative equations
plus one per unknown offset. Root agreement uses two bases throughout.
An incomplete construction or inconsistent root triggers another pass
with a higher evidence target, retaining all observations. The first
complete proposal goes to [[Linear certificates for product trees]].
A failed certificate invokes fallback directly.

## Paired results

Both variants recovered every tree without fallback. Each row below
compares ten seeds for start = 2 with R37. Calls are medians, savings
are sums of paired differences, and wins mean strictly fewer calls.

| Shape | Inputs | R37 | R39 | Wins | Ties | Losses | Calls saved |
|---|---:|---:|---:|---:|---:|---:|---:|
| Random | 32 | 248 | 211 | 6 | 4 | 0 | 227 |
| Comb | 32 | 225 | 225 | 4 | 6 | 0 | 132 |
| Random | 64 | 609 | 609 | 0 | 9 | 1 | −1 |
| Comb | 64 | 449 | 449 | 0 | 10 | 0 | 0 |
| Random | 128 | 1213 | 1213 | 0 | 7 | 3 | −6 |
| Comb | 128 | 1026 | 1026 | 0 | 10 | 0 | 0 |
| Random | 256 | 3054 | 3057.5 | 0 | 8 | 2 | −10 |
| Comb | 256 | 2307 | 2307 | 0 | 10 | 0 | 0 |
| Random | 512 | 6230 | 6230.5 | 0 | 6 | 4 | −8 |
| Comb | 512 | 4611 | 4611 | 0 | 8 | 2 | −23 |

The ten wins were exactly the ten first-pass proposals. They skipped
45 third-column singles on random trees and four on combs. The rest
of the 359 calls saved at 32 inputs came from later columns. At larger
widths the retries filled every third column and cost 48 extra calls
in aggregate. Keep R37 for large trees. A useful next experiment would
measure which early merges force a restart and whether revisiting just
those merges reduces queries.
