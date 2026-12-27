#algorithm #example #characteristic-2

> R36 recovered all 100 teachers with fewer queries than R34 in every
> paired trial. Discovery cost more calls than verification in every run.

> Julia: [learner](https://github.com/MathStruct/FiniteFields/blob/dev-danielb/research/finite_learning/r36_experiment.jl), [tests](https://github.com/MathStruct/FiniteFields/blob/dev-danielb/research/finite_learning/test_r36.jl), [protocol](https://github.com/MathStruct/FiniteFields/blob/dev-danielb/research/finite_learning/r36_protocol.md), [results](https://github.com/MathStruct/FiniteFields/blob/dev-danielb/research/finite_learning/results/r36.csv).
> Proof: [[Linear certificates for product trees]].

## Where do the calls go?

Keep discovery and exact fallback from [[Certifying product tree proposals]].
The teacher is a noiseless read-once binary product tree over $\mathbb F_{16}$
with nonzero gate offsets. Reject a proposal with any zero nonroot offset
before querying. Otherwise check the base, singles and representative
pairs from R35. Each accepted proposal costs exactly $3n-2$ verification
calls. Evaluating a tree still takes linear work per call.

| Inputs | Verification | Random total | Random discovery share | Comb total | Comb discovery share |
|---:|---:|---:|---:|---:|---:|
| 32 | 94 | 275 | 65.8% | 209 | 55.0% |
| 64 | 190 | 661 | 71.3% | 466 | 59.2% |
| 128 | 382 | 1,494.5 | 74.4% | 1,043 | 63.4% |
| 256 | 766 | 3,737.5 | 79.5% | 2,067 | 62.9% |
| 512 | 1,534 | 7,962.5 | 80.7% | 4,628 | 66.9% |

Totals and per-run discovery shares are medians over ten seeds per cell.
Discovery counts matched R34 seed for seed. At 512 inputs the median
totals fell from 137,757.5 and 134,423 respectively, matching R35's
projections. These comparisons concern oracle calls only.

No trial invoked fallback. Tests inject missing and incorrect proposals,
including a case where only the pair probes distinguish the trees.
The successful runs leave open how often discovery fails on other
teacher distributions. The expected cubic fallback bound still applies.
