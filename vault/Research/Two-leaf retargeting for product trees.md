#algorithm #characteristic-2

> R51 tries a second leaf when all 15 changes to the first leaf fail.
> Two rows of mixed derivatives suffice to test all 225 pairs of changes.

> Julia: [shared search](https://github.com/MathStruct/FiniteFields/blob/dev-danielb/research/finite_learning/r33_experiment.jl), [experiment](https://github.com/MathStruct/FiniteFields/blob/dev-danielb/research/finite_learning/r51_experiment.jl), [tests](https://github.com/MathStruct/FiniteFields/blob/dev-danielb/research/finite_learning/test_r51.jl), [protocol](https://github.com/MathStruct/FiniteFields/blob/dev-danielb/research/finite_learning/r51_protocol.md), [benchmark](https://github.com/MathStruct/FiniteFields/blob/dev-danielb/research/finite_learning/bench_r51.jl), [measurements](https://github.com/MathStruct/FiniteFields/blob/dev-danielb/research/finite_learning/results/r51.csv).

## Keeping the incoming leaf live

Use the noiseless read-once trees of [[Learning product trees with nonzero offsets]].
Start with [[One-row retargeting for product trees]]. If its pivot $i$
is blocked, choose the first active leaf $j$ outside the affected set $S$
in active order. If there is none, reconstruct as before.

At the first ancestor of the incoming leaf $h$ meeting the active set,
write the gate as $H B+c$ with $h$ in $B$. The active leaves of $H$
are exactly $S$. Here $H=0$ and $D_iD_h f$ is nonzero. Hence $D_i H$
and $D_h B$ are nonzero. A nonzero change at $i$ makes $H$ nonzero.
Changing $j$ leaves both $H$ and $B$ alone. The common multiplier above
the gate stays nonzero whenever the new $D_i f$ is nonzero. Thus checking
the active derivatives also guarantees that $h$ becomes live.

## Inferring the third derivative

Write $d_a=D_a f$, $b_{ab}=D_a D_b f$ and $p_{ab}=b_{ab}/(d_a d_b)$
at the original point. For three distinct active leaves let $a,b$ be
the closest pair and $c$ the remaining leaf. At their common ancestor
write $f=M U V+C$, with $a,b$ in $U$ and $c$ in $V$. Differentiation
gives $p_{ac}=p_{bc}=1/(M U V)$ and

$$
\frac{D_a D_b D_c f}{d_a d_b d_c}=p_{ab}p_{ac}.
$$

Thus if $p_{ij}=p_{ik}$ use $p_{ij}p_{jk}$, otherwise use
$p_{ij}p_{ik}$. This also works when all three labels coincide.
After multiplying back by the three derivatives the two expressions
become $b_{ij}b_{jk}/d_j$ and $b_{ij}b_{ik}/d_i$ respectively.

Try nonzero increments $u,v$ in nested field enumeration order. The
pivot derivatives become $d_i+v b_{ij}$ and $d_j+u b_{ij}$. By
multiaffinity every other active derivative becomes

$$
d_k+u b_{ik}+v b_{jk}+uv D_iD_jD_k f.
$$

Accept the first pair with no zero derivative. With $m$ active leaves,
the second row adds $m-2$ queries because the first already contains
$b_{ij}$. A successful two-leaf move costs $2m-3$ queries. On failure
the point is unchanged and reconstruction reuses both rows, keeping
the total at $\binom{m}{2}$. These counts exclude local arithmetic.

## Replay

All 82 archived fallback cases recovered the canonical teacher and
matched an external call counter. Wins and losses compare whole runs
with R50. Both include the final all-pairs reconstruction.

| Leaves | Wins / ties / losses | Two-leaf moves / attempts | Full rebuilds | R50 calls | R51 calls |
|---:|---:|---:|---:|---:|---:|
| 128 | 4 / 9 / 0 | 7 / 30 | 23 | 453,710 | 419,660 |
| 256 | 8 / 19 / 2 | 23 / 534 | 511 | 10,851,246 | 10,580,015 |
| 512 | 26 / 12 / 2 | 99 / 1,977 | 1,879 | 115,493,738 | 113,294,184 |
| All | 38 / 40 / 4 | 129 / 2,541 | 2,413 | 126,798,694 | 124,293,859 |

Of 3,482 retargets, 940 succeeded with one row. One blocked case at
512 leaves had no second pivot. Pair queries fell from 104,146,777
to 101,642,697. The overall saving was 2,504,835 calls (1.98%).
Holding other costs fixed projects 126,750,439 calls over 300 cases.

A successful move changes later searches. The four losses in calls
were 12,061 and 3,839 at 256 leaves (six eighths, seed 4607 and four
eighths, seed 4604), then 8,578 and 490 at 512 leaves (two eighths,
seed 4602 and four eighths, seed 4604).

Only 5.1% of second pivots worked. This measures the first eligible
pivot alone. A follow-up could try several distinct second pivots,
reusing every queried pair on failure. Measure success by pivot rank
and elapsed time as well as calls to see where to stop.
