#comparison #characteristic-2

> How the four-leaf blocks connect determines whether the two learners
> take different paths in this sample. Both start with the same discovery
> and certification steps. Only their fallback procedures differ.

> Julia: [protocol](https://github.com/MathStruct/FiniteFields/blob/dev-danielb/research/finite_learning/r65_protocol.md), [benchmark](https://github.com/MathStruct/FiniteFields/blob/dev-danielb/research/finite_learning/bench_r65.jl), [measurements](https://github.com/MathStruct/FiniteFields/blob/dev-danielb/research/finite_learning/results/r65.csv), [analysis](https://github.com/MathStruct/FiniteFields/blob/dev-danielb/research/finite_learning/analyze_r65.py).

## What changes above four leaves?

Take a random permutation of the inputs. Pair adjacent leaves and then
pair adjacent results. Keep those four-leaf subtrees fixed, with exactly
the same offsets. Now connect the blocks in two ways.

- **Quartets.** Join the first two blocks. Attach one more block at a time
  to the running product tree.
- **Balanced.** Pair all adjacent blocks in each round. Carry an unmatched
  last block to the next round. At 768 leaves this produces a root split
  of 512 and 256 leaves.

Each join multiplies its children and adds a nonzero constant in
$\mathbb F_{16}$. The two constructions use the same sequence of gate
constants. The **pairs** control uses the fully paired spine from
[[Paired attachments in product trees]]. Each width and shape uses seeds
6501 through 6506. The matched shapes give six comparisons per width.

## Measurements

All 144 runs recovered the exact labelled tree and gate constants up to
child swaps. R63 made fewer calls and ran faster on all 24 trees requiring
fallback. The balanced trees passed certification without fallback in all
12 cases. Their call counts and allocated bytes matched exactly.

| Leaves | Branches | R37 calls | R63 calls | Time wins | Time change | Bytes change |
|---:|---|---:|---:|---:|---:|---:|
| 512 | Pairs | 23,035,596 | 7,137,888 | 6/6 | −45.44% | −69.91% |
| 512 | Quartets | 23,998,804 | 4,292,415 | 6/6 | −72.91% | −82.60% |
| 512 | Balanced | 35,578 | 35,578 | 2/6 | +0.07% | 0% |
| 768 | Pairs | 70,338,814 | 25,418,792 | 6/6 | −55.33% | −62.64% |
| 768 | Quartets | 72,560,039 | 12,916,102 | 6/6 | −53.95% | −82.35% |
| 768 | Balanced | 58,431 | 58,431 | 3/6 | −0.05% | 0% |

Across these 36 trees, calls fell from 190,027,262 to 49,859,206
(73.76%). That percentage depends on the mix of shapes. For example,
the 768-leaf quartets alone accounted for more than 72 million R37
calls. The balanced trees at that width together needed fewer than
60 thousand. The experiment leaves open where discovery starts failing
as the upper tree becomes more uneven.

Each row sums calls once per teacher. A time win means that R63 took
less time across the two runs on that teacher. For time and cumulative
allocated bytes, divide the two-run median for R63 by that for R37,
take the median ratio across six teachers and report its percentage
change from one. With two observations the median is their mean.

The [protocol](https://github.com/MathStruct/FiniteFields/blob/dev-danielb/research/finite_learning/r65_protocol.md)
uses the timer and warmup from [[Timing the combined product tree learner]].
Each learner ran first once per teacher. Six single-threaded Julia 1.13.1
processes ran concurrently on separate CPUs of one AMD Ryzen 7 7800X3D.
Two runs per learner give limited precision for small timing differences.
Allocated bytes measure cumulative allocation, not peak memory.
