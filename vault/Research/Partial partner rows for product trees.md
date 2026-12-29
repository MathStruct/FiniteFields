#algorithm #characteristic-2

> R54 rejects a second pivot as soon as every move fails a derivative test.
> It preserves the first legal move of R52 at cap sixteen.

> Julia: [recovery](https://github.com/MathStruct/FiniteFields/blob/dev-danielb/research/finite_learning/r33_experiment.jl), [experiment](https://github.com/MathStruct/FiniteFields/blob/dev-danielb/research/finite_learning/r54_experiment.jl), [tests](https://github.com/MathStruct/FiniteFields/blob/dev-danielb/research/finite_learning/test_r54.jl), [protocol](https://github.com/MathStruct/FiniteFields/blob/dev-danielb/research/finite_learning/r54_protocol.md), [benchmark](https://github.com/MathStruct/FiniteFields/blob/dev-danielb/research/finite_learning/bench_r54.jl), [measurements](https://github.com/MathStruct/FiniteFields/blob/dev-danielb/research/finite_learning/results/r54.csv).

## When a row can stop

Use the active order and sixteen-partner limit of
[[Several second pivots for product trees]]. Write $d_i$ for a first
derivative and $b_{ij}$ for a mixed derivative at the current point.
After the one-leaf attempt fails, the whole row at $i$ is known.
For partner $j$ outside $S$, list the 225 pairs of nonzero increments
$(u,v)$ in R52 order, with $v$ varying fastest. Discard pairs where
$d_i+v b_{ij}$ or $d_j+u b_{ij}$ vanishes.

For each remaining active leaf $k$, look up or query $b_{jk}$.
Use the triple derivative $t_{ijk}$ from
[[Two-leaf retargeting for product trees]]. Keep precisely the pairs with

$$
d_k+u b_{ik}+v b_{jk}+uv t_{ijk} \ne 0.
$$

After each step the list is the original grid restricted to moves
passing every test so far, in order. An empty list stays empty under
further tests. Otherwise the first survivor after the last leaf is
exactly R52's choice. Thus the same partners fail and the same point
is reached, including when all partners fail and recovery runs.

## Accounting for incomplete rows

Store each new pair in the row that first queried it. Zero marks an
unknown entry because live pairs have nonzero mixed derivatives
([[Distinct partner labels for product trees]]). A new partner consults
earlier rows. Full recovery checks both orientations before probing.
The cache lasts only until the point changes.

A stop counts only if at least one later pair still needs a query.
Even then another partner may need that pair. A full rebuild always
needs every pair, so it saves no calls. On a successful search every
queried pair belongs to a row that R52 would have completed, and no
pair is queried twice. Consequently R54 can only tie or improve the
oracle count on each teacher.

## Paired replay

All 82 canonical teachers matched. External counts agreed with the
learner. Attempts and successes by rank, full rebuilds, retargets and
non-pair calls all matched the archived R52 cap-sixteen runs.

| Leaves | Attempts | Early stops | R52 calls | R54 calls | Saved |
|---:|---:|---:|---:|---:|---:|
| 128 | 318 | 276 | 396,735 | 392,857 | 3,878 |
| 256 | 6,995 | 6,703 | 9,435,382 | 9,376,902 | 58,480 |
| 512 | 28,843 | 28,414 | 109,962,205 | 109,854,405 | 107,800 |
| All | 36,156 | 35,393 | 119,794,322 | 119,624,164 | 170,158 |

R54 won 74 cases and tied eight. Although 97.9% of attempts stopped
early, the reduction in fallback calls was just 0.14%. All 2,076 full
rebuilds still paid for every pair. At width 512 alone there were
1,707 rebuilds and the reduction was under 0.1%. These are query counts.
The cost of repeatedly filtering the grid was not timed.

A next experiment could test whether partial rows allow more than
sixteen partners to be tried cheaply enough to avoid more rebuilds.
Changing the budget can change later points, so the per-teacher
guarantee above would no longer apply against cap sixteen.
