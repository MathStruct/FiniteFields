#comparison #characteristic-2

> How far can we extend a spine before discovery needs help?
> At 512 leaves, doubling the number of blocks from 16 to 32
> reduced first-pass certifications from 11 of 12 to 1 of 12.

> Julia: [protocol](https://github.com/MathStruct/FiniteFields/blob/dev-danielb/research/finite_learning/r66_protocol.md), [benchmark](https://github.com/MathStruct/FiniteFields/blob/dev-danielb/research/finite_learning/bench_r66.jl), [measurements](https://github.com/MathStruct/FiniteFields/blob/dev-danielb/research/finite_learning/results/r66.csv), [analysis](https://github.com/MathStruct/FiniteFields/blob/dev-danielb/research/finite_learning/analyze_r66.py).

## Shortening the spine

[[Branching and product tree recovery]] tested two ways of joining the
same four-leaf blocks. R66 fills in the shapes between those endpoints.
For each width and seed, keep the same leaf permutation, gate offsets by
index and discovery inputs. Build $L$ balanced levels from the leaves.
Join the first two resulting blocks, then attach the rest one at a time.

For example, 512 leaves at $L=4$ give 32 blocks of 16 leaves. One more
balanced level gives 16 blocks of 32 leaves. The longest path shrinks
from 35 edges to 20 because it traverses $L$ levels inside a block
and $n/2^L-1$ joins above it.

## Fresh trees certified before fallback

Each row gives the number of blocks and the number of successes out
of 12 fresh seeds. The six R65 seeds are separate. Their 24 endpoint
trees reproduced the discovery and certificate counts of both learners.

| Balanced levels | Blocks at 512 | Certified | Blocks at 768 | Certified |
|---:|---:|---:|---:|---:|
| 2 | 128 | 0 | 192 | 0 |
| 3 | 64 | 0 | 96 | 0 |
| 4 | 32 | 1 | 48 | 0 |
| 5 | 16 | 11 | 24 | 5 |
| 6 | 8 | 12 | 12 | 12 |
| 7 | 4 | 12 | 6 | 12 |
| 8 | 2 | 12 | 3 | 12 |

For every fresh seed at each width, once a tree passed, every shorter
spine in the sweep passed too. Across all 252 trials including replay,
133 proposals passed and matched the teacher. The other 119 runs made
no proposal. No certificate rejected a proposal.

## What this tells us about recovery

The shared discovery step of R37 and R63 used its usual 24-column
budget. The benchmark stopped before exact recovery. The misses
therefore tell us when to budget for fallback in [[How to recover a product tree]].
They say nothing about how long that fallback takes.

The mixed results at 16, 24 and 32 blocks make a universal cutoff
unreliable. This experiment changes block size, spine length and
total height together. To separate their effects, one could keep
the same blocks and distribute them across several shorter spines.
