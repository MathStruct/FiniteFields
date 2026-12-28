#example #characteristic-2

> R44 reduced total calls from 197968 to 195365 on 100 fresh trees.
> Eight combs accounted for all the wins. Every random tree tied.

> Julia: [experiment](https://github.com/MathStruct/FiniteFields/blob/dev-danielb/research/finite_learning/r44_experiment.jl), [tests](https://github.com/MathStruct/FiniteFields/blob/dev-danielb/research/finite_learning/test_r44.jl), [protocol](https://github.com/MathStruct/FiniteFields/blob/dev-danielb/research/finite_learning/r44_protocol.md), [benchmark](https://github.com/MathStruct/FiniteFields/blob/dev-danielb/research/finite_learning/bench_r44.jl), [paired results](https://github.com/MathStruct/FiniteFields/blob/dev-danielb/research/finite_learning/results/r44.csv).

## When do stronger leaf checks pay?

[[Derivative sparsity in product trees]] explains why nonzero leaf
multipliers preserve earlier differences on combs. R44 tests the opposite
end of the sparsity range. If at most 10% of the first $3n$ cached
differences vanish, require at least five rows for leaf pairs throughout
discovery. Otherwise keep the three-row minimum of
[[Targeted sampling for product trees]]. The choice uses no extra calls.

Each row covers ten seeds at each of five widths from 32 to 512.
The seed column gives the first seed. Only the last two rows are fresh.
Wins, ties and losses compare R44 with floor three.

| Seed | Shape | Chose five | Floor 3 | Floor 5 | R44 | W / T / L |
|---:|---|---:|---:|---:|---:|---:|
| 2901 | Random | 4 | 114778 | 119333 | 114853 | 1 / 46 / 3 |
| 2901 | Comb | 49 | 85281 | 83460 | 83456 | 8 / 10 / 32 |
| 4301 | Random | 2 | 112119 | 117783 | 112185 | 0 / 48 / 2 |
| 4301 | Comb | 49 | 83997 | 81673 | 81669 | 10 / 8 / 32 |
| 4401 | Random | 0 | 113324 | 119174 | 113324 | 0 / 50 / 0 |
| 4401 | Comb | 50 | 84644 | 82041 | 82041 | 8 / 8 / 34 |

All 900 reconstructions matched the canonical teacher. R44 never used
fallback. On fresh cases four width-512 wins alone saved 2048 calls.
Each loss cost at most four calls. The aggregate saving was 1.31%,
while the median paired change was zero.

The rule separated the two fresh shapes perfectly, but most fresh combs
cost more under floor five. Keep R37 as the default. A follow-up could
vary how often a growing subtree receives a single leaf instead of a
larger subtree and measure savings across that range.
