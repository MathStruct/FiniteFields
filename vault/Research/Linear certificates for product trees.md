#theorem #proof #characteristic-2

> A proposed binary product tree with nonzero internal child offsets
> needs at most $3n-2$ deterministic oracle calls for verification.
> At 512 inputs this reduces the R34 check from 131,329 calls to 1,534.

> Proof below uses the live-point identities in [[Certifying read-once product trees]].
> Julia: [R34 measurements](https://github.com/MathStruct/FiniteFields/blob/dev-danielb/research/finite_learning/results/r34.csv) supply the discovery counts for the projections.

## R35 · Which pairs suffice?

Use the noiseless model of [[Certifying product tree proposals]]. Both
trees have the same $n\ge2$ labelled leaves, each used once, and binary
gates $LR+c$ over $\mathbb F_{16}$. The candidate must have $c\ne0$
at every nonroot gate. Under R34's teacher promise a candidate with a
zero offset there can be rejected locally by R30's flattening theorem.
The argument below even permits zeros in the teacher.

Construct a live point for the candidate as in R30. Compare outputs at
the base and after adding one to each individual coordinate. Stop on any
mismatch. Otherwise the point is live for both trees.

Choose a fixed left and right ordering in the candidate. A leaf represents
itself and each gate inherits its left child's representative. Compare
outputs after adding one to both coordinates of each of these pairs.

1. At every gate, take the representatives of its two children.
2. At every nonroot gate, take its right child's representative and
   the representative of the gate's sibling.

For example, with shape $((1,2),(3,4))$ the first rule gives
$12,34,13$ and the second gives $23,14$. The pair $24$ is unnecessary.

Each first-rule pair has a distinct lowest common ancestor. A second-rule
pair crosses the parent split, replacing one parent's chosen representative
by the other leaf representative on that side. At a given parent the two
possible replacements change different sides. Hence there are exactly
$(n-1)+(n-2)=2n-3$ distinct pairs. Including base and singles gives
$3n-2$ calls on acceptance.

## Why the comparisons force the shape

At a nonroot gate let $a,b$ represent its left and right children and
$c$ its sibling. We have queried $ab$ at the gate, $ac$ at its parent
and $bc$ by the second rule. By R30 the normalized mixed differences
$C_{ij}=D_i f D_j f/D_{ij} f$ label the lowest common ancestors.
Adjacent candidate gate labels differ because the child offset and
scale are nonzero. Agreement therefore forces in the teacher

$$
C_{ab}\ne C_{ac}=C_{bc}.
$$

Of three leaves in a binary tree, two meet strictly below the ancestor
of all three. The two pairs involving the outside leaf share that
ancestor and thus its label. Only $ab$ can be the closer pair here.
Write this constraint as $ab\mid c$. Repeated labels elsewhere do no harm.

Start with the full leaf set and suppose inductively that a candidate
gate's leaf set $S$ is a teacher subtree too. On $S$ join $a,b$ for
each constraint $ab\mid c$ entirely inside $S$. No edge crosses the
teacher subtree's top split, since $a,b$ meet below the three-way
ancestor. The same holds for the candidate.

Each candidate child is connected. Indeed every gate inside that child
contributes an edge joining its two child representatives, since its
sibling lies in $S$. From singleton leaves upwards these edges connect
the entire child. Thus there are exactly two components, forcing the
same split in both trees. Recurse on each component down to singletons.
This also covers two leaves with no constraints.

## Why the offsets agree

The first rule now gives a shared label $C$ at every corresponding gate.
Starting from the common single differences as leaf scales, child scales
$u,v$ give child values $C/u,C/v$ and parent scale $uv/C$ by R30.
All denominators are nonzero. This determines all nonroot values,
and the base probe gives the root value. Subtracting each child product
from its parent value recovers every offset. Conversely equal functions
pass every comparison.

## Effect on R34

Keeping the archived 512-input discovery counts and adding 1,534 calls
per successful proposal gives projected median totals of **7,962.5**
for random trees and **4,628** for combs. All those proposals passed
the full check. These are arithmetic projections. R34 still runs the
full check, and missing or rejected proposals still require fallback.

[[Benchmarking linear product tree certificates]] tests these projections.
