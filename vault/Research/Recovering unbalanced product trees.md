#algorithm #characteristic-2

> R29 recovered the function in all 1,200 trials. At 128 inputs, excluding zero
> offsets raised exact layout recovery from 0/200 to 200/200 on the same trees.

> Julia: [protocol](https://github.com/MathStruct/FiniteFields/blob/dev-danielb/research/finite_learning/r29_protocol.md), [solver](https://github.com/MathStruct/FiniteFields/blob/dev-danielb/research/finite_learning/r29_experiment.jl), [results](https://github.com/MathStruct/FiniteFields/blob/dev-danielb/research/finite_learning/results/r29.csv).

## R29 · One merge at a time

[[Adaptive sampling for product trees]] assumed all leaves had equal depth.
Keep the same noiseless chosen inputs over $\mathbb F_{16}$ and the same gates
$LR+c$. Each variable still appears once. Merge the first matching pair,
put the parent first and let every other group wait. This allows a single
leaf to meet a subtree of any height.

For raw child values $L,R$ and output derivatives $A,B$, the sibling test
from [[Matching product tree derivatives]] requires $A(L+u)=B(R+v)$.
If the left child is a leaf, $u=0$. One row with $B\ne0$ determines $v$.
Check every usable row, including those with $B=0$. Swap sides for a right leaf.

## What depth cost

Each row covers 100 trees with independent uniform offsets. A random tree
merges two uniformly chosen active nodes at each step. A comb starts with
two leaves and attaches one new leaf per step. Heights, calls and times are medians.

| Shape | Inputs | Height | Points median / max | Calls | ms | Exact layouts |
|---|---:|---:|---:|---:|---:|---:|
| Random | 32 | 9 | 5 / 10 | 181 | 0.099 | 32 |
| Comb | 32 | 31 | 4 / 5 | 148 | 0.065 | 25 |
| Random | 64 | 11 | 6.5 / 11 | 438.5 | 0.567 | 11 |
| Comb | 64 | 63 | 4 / 6 | 276 | 0.252 | 6 |
| Random | 128 | 14 | 8 / 17 | 1048 | 4.373 | 0 |
| Comb | 128 | 127 | 5 / 6 | 661 | 1.318 | 0 |

The deepest trees took fewer points. One possible reason is that every
merge above the bottom of a comb has a leaf sibling. Its value at a base
point is always nonzero, and the fit has only one unknown offset.

## Which layout can be learned?

When an inner offset vanishes, $(ab+0)c+h=a(bc+0)+h$ on every input.
Even a perfect oracle cannot distinguish these two layouts. Comparing the
remaining nonzero gates by their descendant variables and offsets, retaining
the root, certified every returned function. With all offsets sampled from
the 15 nonzero values, every layout also matched. These are sample results.
Greedy matching can still choose a spurious pair on a short transcript.

## Why fresh checks can miss errors

Change only the bottom offset of a 128-input comb by $\delta\ne0$.
Each higher gate multiplies the difference by its leaf, so the final
difference is $\delta$ times the product of the other 126 leaves.
Under independent uniform inputs all 16 fresh checks miss the change
with probability $(1-(15/16)^{126})^{16}\approx99.53\%$.
A single all-nonzero input detects this specific change. The reported
success counts rely on comparing recovered gates with the known teacher.
