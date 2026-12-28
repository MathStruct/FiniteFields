#algorithm #characteristic-2

> A single well-chosen point and its first and second differences reveal sibling groups.
> All 300 reconstructed trees computed the teacher’s function. Six grouped leaves differently.

> Julia: [protocol](https://github.com/MathStruct/FiniteFields/blob/dev-danielb/research/finite_learning/r26_protocol.md), [solver](https://github.com/MathStruct/FiniteFields/blob/dev-danielb/research/finite_learning/r26_experiment.jl), [results](https://github.com/MathStruct/FiniteFields/blob/dev-danielb/research/finite_learning/results/r26.csv).

## R26 · Which leaves share a parent?

Keep the balanced tree from [[Recovering hidden product tree layouts]].
Each internal node multiplies its children and adds a private constant in
$\mathbb F_{16}$. R26 can choose inputs. R25 observed random rows, so its
sample counts answer a different question.

Write $D_i$ for the change under adding one to coordinate $i$ and $D_{ij}$
for the iterated difference. Multiaffinity makes these exact partial derivatives.
Choose a point with nonzero coordinates and all $D_i f$ nonzero. Every
non-root subtree then has nonzero value because it multiplies the derivative
of a leaf in its sibling. For each pair compute

$$
C_{ij}=\frac{D_i f\,D_j f}{D_{ij} f}.
$$

If the lowest common ancestor has children with values $u,v$ and the
output derivative with respect to that ancestor is $s$, the two first
derivatives are $sv D_i u$ and $su D_j v$. The mixed derivative is
$s D_i u D_j v$, also nonzero. Thus the pair records $suv$.
A child’s corresponding label differs from its parent’s by the child’s
offset times its own output derivative. Equal adjacent labels therefore
mean a zero offset.

At each level compare two groups’ labels to every other active group,
using one representative leaf per group. Siblings agree everywhere.
For nonsiblings, each internal node strictly below their common ancestor
on either path has a side branch containing another active group. That
group compares the node’s label directly with the common ancestor’s.
Agreement forces every intervening offset to vanish. These products can
be reassociated freely. The interchangeable groups come in whole sibling
pairs, so greedy pairing can always finish the level.

Start each leaf with scale $D_i f$. For paired groups with scales $a,b$
and shared pair label $c$, their values are $c/a,c/b$. Divide $a$ by
the second value for the parent scale. Subtract the stored child product
from each recovered internal value to obtain its offset. The observed
output supplies the root value.

| Inputs | Equal functions | Same layout | Median calls | Max calls | Median µs |
|---:|---:|---:|---:|---:|---:|
| 8 | 100/100 | 100/100 | 37 | 64 | 14.0 |
| 16 | 100/100 | 98/100 | 154 | 273 | 43.1 |
| 32 | 100/100 | 96/100 | 628 | 1585 | 158.5 |

All six layout differences disappear when zero-offset products are
flattened. Matching the sampled layout does not establish uniqueness.
For $n$ inputs and $A$ attempts, calls total $A(n+1)+\binom n2$ on success.
At 32 inputs the median was four attempts. Finding a usable point may
dominate at larger widths. The pair table takes quadratic space and the
direct sibling comparisons take at most cubic time excluding oracle work.
