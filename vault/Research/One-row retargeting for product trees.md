#algorithm #characteristic-2

> R50 tries to revive an incoming leaf by changing one active input.
> A single row of mixed derivatives tests all 15 nonzero increments.

> Julia: [shared search](https://github.com/MathStruct/FiniteFields/blob/dev-danielb/research/finite_learning/r33_experiment.jl), [experiment](https://github.com/MathStruct/FiniteFields/blob/dev-danielb/research/finite_learning/r50_experiment.jl), [tests](https://github.com/MathStruct/FiniteFields/blob/dev-danielb/research/finite_learning/test_r50.jl), [protocol](https://github.com/MathStruct/FiniteFields/blob/dev-danielb/research/finite_learning/r50_protocol.md), [benchmark](https://github.com/MathStruct/FiniteFields/blob/dev-danielb/research/finite_learning/bench_r50.jl), [measurements](https://github.com/MathStruct/FiniteFields/blob/dev-danielb/research/finite_learning/results/r50.csv).

## Which increments work?

Use the noiseless read-once trees of [[Learning product trees with nonzero offsets]].
At the last equal endpoint, let $A$ be the live leaves and $h$ the
incoming leaf. Retargeting occurs when $D_h f=0$ but some active
derivative changes across the step in $h$. Choose the first such
leaf $i$ in active order. Then $D_iD_h f\ne 0$.

Every variable occurs once, so the polynomial is affine in each
variable. At $x+\delta e_i$ the incoming derivative is
$\delta D_iD_h f$, nonzero for every nonzero increment. The derivative
at $i$ stays fixed. For every other active leaf $j$ the new derivative is

$$
D_j f(x)+\delta D_iD_j f(x).
$$

A zero mixed derivative imposes no constraint. Otherwise characteristic
two gives exactly one forbidden increment, $D_j f(x)/D_iD_j f(x)$.
The reference record already supplies the output and single derivatives.
One additional evaluation at $x+e_i+e_j$ supplies each mixed derivative.

With $m=|A|$, the row costs $m-1$ queries. For $m\le15$ at least one
of the 15 nonzero increments survives. At $m=16$ a comb can exclude all
15. Set every leaf to one and choose successive offsets so that the
spine before each product visits each nonzero value once, starting at
one. Changing the first leaf adds the same increment at every spine
step, so each side leaf forbids a different increment. The test exercises
this boundary with a singleton target.

If no increment works, the input is unchanged and full reconstruction
can reuse the row. This costs $\binom{m}{2}$ queries in total for that
retarget. A successful move changes the point used in later searches,
so the local bound does not imply a saving over the entire run.

## Replay

Compare with [[Short-circuiting product tree comparisons]] on the same
82 archived fallbacks. Both learners keep the final all-pairs recovery.

| Leaves | Fewer calls / cases | One-row successes / retargets | R49 calls | R50 calls | Reduction |
|---:|---:|---:|---:|---:|---:|
| 128 | 13 / 13 | 153 / 186 | 828,918 | 453,710 | 45.3% |
| 256 | 28 / 29 | 359 / 895 | 13,023,983 | 10,851,246 | 16.7% |
| 512 | 39 / 40 | 429 / 2,419 | 121,303,077 | 115,493,738 | 4.8% |
| All | 80 / 82 | 941 / 3,500 | 135,155,978 | 126,798,694 | 6.2% |

All 82 recovered the teacher exactly. The two losses both involved more
retargets. At 256 leaves (four eighths, seed 4601) the count rose from
22 to 27 and cost 34,246 extra queries. At 512 leaves (two eighths,
seed 4605) it rose from 65 to 67 and cost 11,431 extra queries.

Pair queries fell from 112,506,228 to 104,146,777. Holding discovery,
certification and the other 218 cases fixed projects 129,255,274 calls
over the original 300 cases. This is a retrospective query comparison.

At 512 leaves the chosen row excluded every nonzero increment in 1,990
of 2,419 retargets. A next experiment could try changing two leaves
before rebuilding, measuring how often the second leaf permits a move
and whether the extra probes pay for themselves.
