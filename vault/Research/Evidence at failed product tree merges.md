#example #characteristic-2

> Every final attempt first went wrong by merging unrelated subtrees.
> Doubling the pool exposed 42 of 82 errors with the preceding choices fixed.

> Julia: [experiment](https://github.com/MathStruct/FiniteFields/blob/dev-danielb/research/finite_learning/r47_experiment.jl), [tests](https://github.com/MathStruct/FiniteFields/blob/dev-danielb/research/finite_learning/test_r47.jl), [protocol](https://github.com/MathStruct/FiniteFields/blob/dev-danielb/research/finite_learning/r47_protocol.md), [benchmark](https://github.com/MathStruct/FiniteFields/blob/dev-danielb/research/finite_learning/bench_r47.jl), [diagnostic results](https://github.com/MathStruct/FiniteFields/blob/dev-danielb/research/finite_learning/results/r47.csv).

## Which decision failed first?

In [[Growing the sample budget for product trees]], 82 cases reached
exact fallback without a certificate attempt. Replay discovery on those
same teachers and seeds. At each budget the learner tries targets three
through eight. Inspect the final attempt at target eight and 96 columns.
Map each accepted merge back to the teacher while the structure and
offsets agree. This separates a wrong decision from a stall where every
accepted merge was correct.

Hold the correct prefix and the disputed pair fixed. For each column
where both representative scales are nonzero, divide each representative
difference by its scale to obtain $A,B$. The row is informative when at
least one of these values is nonzero. For raw subtree products $L,R$
and proposed offsets $u,v$, a contradiction means

$$
A(L+u) \ne B(R+v).
$$

Continue the R46 extension stream for 96 more columns offline. Test
every row and also rerun the original fit on the fixed pair. The fit
can stop early or accept a solved equation at the end of the pool even
when it has fewer informative rows than requested. Two leaves already
have known offsets, so they can pass with zero informative rows.

## Results

All 82 discovery counts matched R46. The first divergence in every
final attempt was a structural error. Of these, 52 joined two leaves,
23 joined a leaf and a subtree, and seven joined two internal nodes.
No disputed pair had more than four informative rows in the original
96 columns. None had a contradiction there.

| Width | Cases | No informative row through 96 | Contradicted in 97–192 | No informative row through 192 |
|---|---:|---:|---:|---:|
| 128 | 13 | 2 | 11 | 0 |
| 256 | 29 | 14 | 15 | 10 |
| 512 | 40 | 25 | 16 | 19 |
| Total | 82 | 41 | 42 | 29 |

The new block supplied 100 informative rows across 42 pairs. Of these
rows, 95 contradicted the accepted equation. The fitter rejected exactly
those 42 pairs. The other 40 received no new informative rows. At width
512, 32 of 40 first errors joined two leaves.

These are local rejections on selected failures. Changing the pool can
also change earlier decisions, so the 42 rejections do not establish
42 recoveries. A next experiment could defer leaf pairs with no
informative rows while other merges remain available. Measure both false
merges and stalls on the full R45 cohort, including previous successes.
