#comparison #characteristic-2

> On the small product circuits tested in R15–R22, caching made local search fast.
> Exact enumeration recovered every held-out GF(4) tree, but at about 35 times
> the fit time. No challenger met both the accuracy and time requirements.

> Julia: [R22 protocol and decision rule](https://github.com/MathStruct/FiniteFields/blob/d77c43c/research/finite_learning/r22_protocol.md),
> [experiment](https://github.com/MathStruct/FiniteFields/blob/d77c43c/research/finite_learning/r22_experiment.jl),
> [per-fit data](https://github.com/MathStruct/FiniteFields/blob/d77c43c/research/finite_learning/results/r22.csv),
> [cell summaries](https://github.com/MathStruct/FiniteFields/blob/d77c43c/research/finite_learning/results/r22_cells.csv) and
> [paired intervals](https://github.com/MathStruct/FiniteFields/blob/d77c43c/research/finite_learning/results/r22_intervals.txt).
> Lean: [[Exact pullback of change costs]] gives the identities behind the score tables.

## Two ways to be exact

Suppose a teacher maps four field elements to one label by
$$
y=(ab+u)(cd+v)+w.
$$
A learner sees labelled examples and searches for three biases. It can score
every change to one bias exactly and still miss a better combination.
On the ordinary GF(4) tree with 128 training examples, cached search recovered
the teacher's function in 9 of 20 trials. Scoring all 64 triples under the
R20 noise model recovered it in 20 of 20. Recovery means agreement on all
256 inputs, even when several parameter choices might fit the training set.

Sharing makes scoring itself delicate. When the same bias feeds both
factors, changing it by $h$ adds $h^2$ as well as the two linear terms.
Scoring each occurrence separately misses that term. In the
[R18 pilot](https://github.com/MathStruct/FiniteFields/blob/d77c43c/research/finite_learning/r18_protocol.md)
the independent approximation increased training loss in 22 of 215 coupled
sweeps. Joint accounting fixes that error. It leaves the choice of which
combinations to try open.

## What the held-out trials say

R22 used 20 fresh seeds and 1,520 fits. The GF(4) grid crossed two or four
branches, one or two preprocessing multiplications, tied or separate branch
biases and 16 or 128 examples. Probabilistic fits used only the ordinary
tree. The GF(16) tree used 128 or 2,048 examples and teachers from three
subfield strata. Each comparison pairs the same seeds and cells. Positive
gains mean fewer test errors. Speed above one means faster than cached search.

| Method vs cached search | Test gain in percentage points (95% interval) | Relative speed |
|---|---:|---:|
| Exact change tables | 0 [0, 0] | 0.677× |
| Exact posterior mode | 39.22 [27.27, 50.74] | 0.029× |
| Loopy belief propagation | 37.73 [26.09, 48.79] | 0.00030× |
| Progressive subfields | 1.21 [−2.02, 4.58] | 0.240× |

The table and coordinate searches returned identical models in all 320
grid trials. Doubling width on the shallow untied circuit at 128 examples
raised mean cached fit time from 1.79 to 14.06 microseconds and lowered
recovery from 45% to 25%. Width also changes the number of biases here.
These measurements do not establish an asymptotic scaling law.

Exact enumeration recovered 40 of 40 functions across both sample sizes.
Belief propagation met its numerical stopping criterion in every trial,
yet on seed 2203 with 16 examples it missed 38 of 64 test labels.
Progressive training beat nested random subsets by 13.70 points, but the
interval against direct search included zero. For full-degree GF(16)
teachers, cached search still recovered zero of 20 functions at 2,048
examples. Simply adding examples did little for that search procedure.

Advancement required either a two-point gain within twice the fit time or
a 1.25× speedup within one point of accuracy, using paired interval bounds
against every designated comparator. No candidate qualified. The planned
cellular automaton transfer therefore remains untested.

## Proposed experiment · Can a change of variables close the gap?

For this particular tree, expand the product and move the known term left.
$$
y-abcd = (cd)u + (ab)v + t, \qquad t=uv+w.
$$
Each example now gives a linear equation with row $(cd,ab,1)$. Three
independent rows determine $u,v,t$ uniquely. Recover $w=t-uv$ and check
the remaining rows. This gives a direct test of the search explanation
for the GF(16) failures, using the same hypothesis class.

First replay the failed seeds and report recovery by matrix rank. A
full-rank failure of coordinate search would isolate a search failure
on an identifiable problem. Keep rank-deficient trials visible. Then
compare time and recovery on fresh seeds against cached search and
enumeration. For a harder follow-up, tie $u=v$ or add branches and
measure how often a lifted linear solution respects the original parameter
constraints. See [[Learning as decoding]] for the broader approach.
