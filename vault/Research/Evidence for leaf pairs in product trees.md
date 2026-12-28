#example #characteristic-2

> Asking for five informative rows on leaf pairs saved ten retries across
> 100 teachers but cost 2,734 extra oracle calls. Keep the R37 default.

> Julia: [experiment](https://github.com/MathStruct/FiniteFields/blob/dev-danielb/research/finite_learning/r42_experiment.jl), [tests](https://github.com/MathStruct/FiniteFields/blob/dev-danielb/research/finite_learning/test_r42.jl), [protocol](https://github.com/MathStruct/FiniteFields/blob/dev-danielb/research/finite_learning/r42_protocol.md), [benchmark](https://github.com/MathStruct/FiniteFields/blob/dev-danielb/research/finite_learning/bench_r42.jl), [paired results](https://github.com/MathStruct/FiniteFields/blob/dev-danielb/research/finite_learning/results/r42.csv).

## Do stronger leaf checks pay for themselves?

In [[First merge errors in product trees]], 33 of 58 stalled R37 first
proposals went wrong on two leaves. Raise the evidence target only when
both children are original leaves. A row counts if either derivative is
nonzero. As in [[Targeted sampling for product trees]], the target is
soft at the 24-column limit. Retries reuse observations and raise the
global target, which takes precedence once it exceeds the leaf floor.

Each floor sees the same ten seeds per shape at each width from 32 to
512 by powers of two. All 300 reconstructions were exact without fallback.
Wins, ties and losses compare total calls against R37 on the same teacher.

| Leaf floor | Runs needing retries | Total retries | Total calls | Wins / ties / losses |
|---|---:|---:|---:|---:|
| 3 (R37) | 58 | 83 | 200,059 | — |
| 4 | 56 | 81 | 200,818 | 3 / 55 / 42 |
| 5 | 56 | 73 | 202,793 | 10 / 15 / 75 |

At five, eight combs saved calls and 33 spent more. Each comb loss
cost at most four calls, while the largest saving was 512. Together
the 50 combs saved 1,821 calls. The 50 random trees spent 4,555 more.
The aggregate weights wide trees heavily. These trials give no evidence
that the learner can identify the favorable cases before paying for probes.
