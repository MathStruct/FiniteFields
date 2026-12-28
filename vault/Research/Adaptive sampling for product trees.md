#algorithm #characteristic-2

> Trying one more point whenever reconstruction failed recovered all 300 fresh
> functions. At 512 inputs the median was ten points and the maximum was sixteen.

> Julia: [protocol](https://github.com/MathStruct/FiniteFields/blob/dev-danielb/research/finite_learning/r28_protocol.md), [solver](https://github.com/MathStruct/FiniteFields/blob/dev-danielb/research/finite_learning/r28_experiment.jl), [results](https://github.com/MathStruct/FiniteFields/blob/dev-danielb/research/finite_learning/results/r28.csv).

## R28 · When to stop

[[Matching product tree derivatives]] used 24 base points. On fresh
trees, even the 12 points that sufficed for every earlier 128-input
teacher left one unresolved at that width.

Start at two points. Reuse all oracle answers when adding a point.
Run the sibling matcher again, then check the candidate on the base
points and all single-coordinate perturbations. Require agreement
on 16 fresh uniform inputs as well. Stop at 24 points if necessary.

| Inputs | Recovered at 8 / 12 / 16 / 24 fixed points, each out of 100 | Adaptive recovered | Median / p95 / max points | Median calls | Exact layouts |
|---|---|---|---|---|---|
| 128 | 90 / 99 / 100 / 100 | 100 | 7 / 9 / 13 | 919 | 80 |
| 256 | 51 / 100 / 100 / 100 | 100 | 8 / 11 / 12 | 2,072 | 71 |
| 512 | 10 / 91 / 100 / 100 | 100 | 10 / 13 / 16 | 5,146 | 45 |

At 512 inputs the median adaptive run took 14.84 ms against 16.06 ms
for 16 fixed points and 23.54 ms for 24. Repeating the matching work
costs time even when it saves queries.

All fixed-budget misses were abstentions. Verification rejected no
candidate in this panel, so the results do not measure how much it
improves accuracy. It did catch the four-input counterexample from R27.
The table reports empirical recovery under the balanced noiseless model.
Zero offsets allow different layouts to compute the same function.
