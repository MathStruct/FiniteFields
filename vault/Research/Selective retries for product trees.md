#algorithm #example #characteristic-2

> Four selective retries rescued 17 of 90 stalled proposals.
> All savings occurred at 32 or 64 inputs in this paired benchmark.

> Julia: [learner](https://github.com/MathStruct/FiniteFields/blob/dev-danielb/research/finite_learning/r40_experiment.jl), [tests](https://github.com/MathStruct/FiniteFields/blob/dev-danielb/research/finite_learning/test_r40.jl), [protocol](https://github.com/MathStruct/FiniteFields/blob/dev-danielb/research/finite_learning/r40_protocol.md), [results](https://github.com/MathStruct/FiniteFields/blob/dev-danielb/research/finite_learning/results/r40.csv), [R39](https://github.com/MathStruct/FiniteFields/blob/dev-danielb/research/finite_learning/results/r39.csv), [R37](https://github.com/MathStruct/FiniteFields/blob/dev-danielb/research/finite_learning/results/r37.csv).

## Which merge should be revisited?

Start with the two-row arm of [[Two initial samples for product trees]].
When construction stalls or root agreement fails, recheck accepted
merges in order with the evidence target raised from two to three.
The first fit that fails or changes identifies a suspect step. This
test cannot establish which earlier decision first departed from the teacher.

Replay with that step strengthened, keeping previous strengthened steps.
Deterministic pair order and unchanged fits reproduce the prefix from
cache. Replay still costs computation, and auditing can request fresh
probes. The minimum scan and root check stay at two columns.
After four repairs or an audit with no discrepancy, resume global
targets three through eight if construction still fails.

The shared cache bounds discovery by $24(n+1)$ calls. Every candidate
still faces [[Linear certificates for product trees]] and a missing
or rejected candidate still invokes the exact R33 learner under the
same noiseless product tree promise.

## Paired teacher calls

Each width combines ten random and ten comb trees at seeds 2901–2910.
Wins, ties and losses compare total calls with R37. Savings sum baseline
calls minus R40 calls. The R39 baseline uses two initial evidence rows.

| Inputs | Wins / ties / losses | Saved vs R37 | Saved vs R39 |
|---:|:---:|---:|---:|
| 32 | 18 / 2 / 0 | 511 | 152 |
| 64 | 9 / 10 / 1 | 212 | 213 |
| 128 | 0 / 16 / 4 | −11 | −5 |
| 256 | 0 / 18 / 2 | −12 | −2 |
| 512 | 0 / 11 / 9 | −188 | −157 |
| Total | 27 / 57 / 16 | 512 | 201 |

Ten proposals completed immediately, eight more at 32 inputs and
nine at 64 after repair. The other 73 needed global retries. All
100 passed verification and matched the canonical teacher without
fallback. Against R39 there were 17 wins, 73 ties and ten losses.

Keep R37 for larger trees. The observed cutoff needs testing on
fresh seeds before using it as a dispatch rule.
