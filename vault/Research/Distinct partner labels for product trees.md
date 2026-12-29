#algorithm #characteristic-2

> R53 tries four partners, giving priority to distinct normalized labels.
> The first mixed derivative row already contains the data needed to order them.

> Julia: [shared search](https://github.com/MathStruct/FiniteFields/blob/dev-danielb/research/finite_learning/r52_experiment.jl), [experiment](https://github.com/MathStruct/FiniteFields/blob/dev-danielb/research/finite_learning/r53_experiment.jl), [tests](https://github.com/MathStruct/FiniteFields/blob/dev-danielb/research/finite_learning/test_r53.jl), [protocol](https://github.com/MathStruct/FiniteFields/blob/dev-danielb/research/finite_learning/r53_protocol.md), [benchmark](https://github.com/MathStruct/FiniteFields/blob/dev-danielb/research/finite_learning/bench_r53.jl), [measurements](https://github.com/MathStruct/FiniteFields/blob/dev-danielb/research/finite_learning/results/r53.csv).

## Selection rule

Use the same noiseless teachers and retargeting procedure as
[[Several second pivots for product trees]]. Once a single change at
$i$ fails, scan active partners $j$ outside $S$ in their original order.
Keep the first occurrence of each label

$$
\lambda_{ij}=\frac{d_i d_j}{b_{ij}},
$$

where $d$ denotes first derivatives and $b$ mixed derivatives at the
current point. These are the labels used in the active reconstruction
of [[Benchmarking exact product tree recovery]]. For fixed $i$, equal
labels correspond to equal forbidden changes $d_j/b_{ij}$ at $i$.
The hypothesis is that different exclusions offer more ways to revive
the incoming leaf. The label alone does not describe the entire second row.

Append skipped partners in their original order and try at most four.
Each trial still uses the grid from [[Two-leaf retargeting for product trees]].
The ordering reads only cached values. The CSV counts a changed order
when the proposed prefix of up to four differs from active order, even
if an earlier success ends the search before the first difference.

## Why the division is defined

At the lowest common ancestor of active leaves $i,j$, write the
output as $s(LR+c)+t$, with $i$ in $L$ and $j$ in $R$. The read-once
property makes $s,t$ independent of both leaves. By the live-set
invariant of [[Learning product trees with nonzero offsets]], both
$s(D_iL)R$ and $sL(D_jR)$ are nonzero. Hence their shared factors
give $b_{ij}=s(D_iL)(D_jR)\ne0$. This argument concerns two active
leaves. The incoming leaf need not yet be live.

## Paired replay

All 82 canonical teachers and external call counts matched. Each row
compares the same teachers and learner seeds. The two fixed orders
come from R52.

| Leaves | First four | Distinct first, cap four | First sixteen |
|---:|---:|---:|---:|
| 128 | 399,944 | 398,640 | 396,735 |
| 256 | 10,216,067 | 10,200,278 | 9,435,382 |
| 512 | 112,336,028 | 112,137,417 | 109,962,205 |
| All | 122,952,039 | 122,736,335 | 119,794,322 |

The proposed prefix changed in 1,124 of 2,542 searches with an
eligible partner, across 76 teachers. Against the first four, R53 won
18 times, tied 57 and lost seven. Two 512-leaf teachers (six eighths,
seed 4609 and eight eighths, seed 4605) contributed 156,784 of the
215,704 net calls saved. Full rebuilds fell from 2,297 to 2,282.

R53 closed only 6.83% of the 3,157,717-call gap between the fixed
budgets. Against sixteen it won 18 times, tied 16 and lost 48.
Keep sixteen as the comparison for minimizing aggregate calls.
These measurements do not compare runtime.
