#example #characteristic-2

> R44 saved 459 of 161,770,178 calls on 200 intermediate trees.
> Exact fallback consumed 99.6% of calls and dominated the comparison.

> Julia: [experiment](https://github.com/MathStruct/FiniteFields/blob/dev-danielb/research/finite_learning/r45_experiment.jl), [tests](https://github.com/MathStruct/FiniteFields/blob/dev-danielb/research/finite_learning/test_r45.jl), [protocol](https://github.com/MathStruct/FiniteFields/blob/dev-danielb/research/finite_learning/r45_protocol.md), [benchmark](https://github.com/MathStruct/FiniteFields/blob/dev-danielb/research/finite_learning/bench_r45.jl), [paired results](https://github.com/MathStruct/FiniteFields/blob/dev-danielb/research/finite_learning/results/r45.csv).

## How far does the comb result extend?

Start a spine with two randomly labelled leaves. At each step attach a
single leaf or a product of two fresh leaves plus a nonzero offset.
Every spine gate also adds a nonzero offset. For a target fraction $k/8$
of the remaining leaves, form $\lfloor (n-2)k/16\rfloor$ pairs and
shuffle the attachments. Even at 100% the tree still has a long spine.

A pair can evaluate to zero even with two nonzero inputs. When it does,
multiplication by that pair erases earlier differences in that sample.
A single nonzero leaf always preserves them. This gives a reason to test
the 10% cutoff in [[Mostly nonzero derivatives in product trees]] as the
number of pairs increases.

For each fraction we used ten seeds (4601–4610) at each width
32, 64, 128, 256 and 512. The three learners saw the same teacher
and started with the same random seed. Shapes shared leaf permutations
at each width and seed, so the comparisons are descriptive.

## Results

All 900 recoveries matched the canonical teacher. The fixed columns give
total oracle calls with three or five rows required for leaf pairs.
R44 chooses five when at most 10% of the initial differences vanish.
Wins, ties and losses compare R44 with three. Fallback counts are for R44.

| Target | Three | Five | R44 | Chose five | W/T/L | Fallback cases |
|---|---:|---:|---:|---:|---:|---:|
| 0% | 84,801 | 82,305 | 82,305 | 50 | 10/7/33 | 0 |
| 12.5% | 33,305,676 | 33,302,841 | 33,305,030 | 16 | 4/34/12 | 9 |
| 25% | 41,226,498 | 41,226,974 | 41,226,622 | 7 | 0/43/7 | 19 |
| 50% | 43,287,485 | 43,288,419 | 43,287,548 | 3 | 0/47/3 | 27 |
| 75% | 43,950,519 | 43,951,983 | 43,950,519 | 0 | 0/50/0 | 29 |
| 100% | 46,241,956 | 46,243,899 | 46,241,956 | 0 | 0/50/0 | 32 |

Excluding the two endpoints as planned, R44 used 161,769,719 calls
(4 wins, 174 ties, 22 losses). All wins came at 12.5%. The 84 fallback
cases consumed 161,128,871 calls in fallback alone. By increasing width,
fallback occurred in 0, 0, 16, 29 and 39 of 40 cases respectively.

Keep [[Targeted sampling for product trees]] as the default. A follow-up
could test whether sampling more than 24 columns when evidence runs out
avoids enough fallbacks to pay for the extra calls. The current data do
not establish why discovery failed.
