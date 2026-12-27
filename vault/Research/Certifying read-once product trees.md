#theorem #proof #characteristic-2

> A proposed tree on $n$ inputs can be checked deterministically with
> $1+n+\binom n2$ oracle calls. The guarantee depends on knowing that
> both functions belong to the same class of read-once trees.

> Julia: [Tree29, eval26 and canonical26](https://github.com/MathStruct/FiniteFields/blob/dev-danielb/research/finite_learning/r29_experiment.jl) define the model and comparison.
> Proof below extends [[Finding product tree siblings with chosen inputs]] to arbitrary shapes.

## R30 · What does one point determine?

Let each of $n\ge2$ labelled variables occur once in a full binary tree
over $\mathbb F_{16}$. Every gate computes $LR+c$ with its own constant.
Flatten each nonroot gate with zero offset into its parent, allowing
products of any arity. Ignore the order of factors.

Call a point **live** if adding one to any single coordinate changes the
output. At a live point, the output and all evaluations obtained by adding
one to one or two distinct coordinates uniquely determine the flattened
tree, including every retained offset.

## Recovering the tree

Write $s_v$ for the derivative of the output with respect to the value
of node $v$. It is the product of sibling values on the path to the root,
where the root scale is one. Multiaffinity makes each first difference
exactly the leaf scale. Every nonroot value is nonzero at a live point,
since it appears in the scale of a leaf in a sibling branch. Thus all
scales are nonzero, even when the output vanishes.

Label each internal node by $C_v=s_v(v-c_v)$, using $v$ also for its
value. For leaves $i,j$ whose lowest common ancestor is $v$, the probes give

$$
C_{ij}=\frac{D_i f\,D_j f}{D_{ij} f}=C_v.
$$

Indeed, in a binary refinement with children $L,R$ containing $i,j$
respectively, the mixed difference is $s_v D_i L D_j R$, nonzero by
liveness. The first differences have the extra factors $R,L$ respectively
and each includes $s_v$. For an internal child $w$ of $v$,
$C_v=s_w w$, so $C_v-C_w=s_w c_w$. Flattening removes exactly the
equal-label edges between internal nodes.

Start with all leaves active. Two active nodes are siblings in the
flattened tree exactly when their labels to every third active node agree.
Siblings pass because the two common ancestors with any third node coincide.
For nonsiblings let $v$ be their common ancestor of greatest depth.
On at least one path down from $v$ the immediate child is internal.
Pick a third active node in another branch of that child. Its two labels
are those of the child and $v$, which differ. Repeated labels farther
apart cause no ambiguity.

A deepest internal node always supplies a pair. Merge any passing pair.
If the parent has more children, introduce a binary zero-offset gate for
the pair. Otherwise use the parent itself. Replace the pair by that gate
and keep either representative for comparisons outside it. This preserves
the flattened tree above the active nodes and the label rule, so the
argument applies until only the root remains.

For pair label $C$ and scales $a,b$, the two values are $C/a,C/b$.
The new scale is $ab/C$. Store the product of the values. When the merged
node's value becomes known at its next merge, subtract that stored product
to obtain its offset. Use the observed output for the final subtraction.
Thus a fixed tie order reconstructs a binary refinement from the probes
alone. Flattening it recovers the original reduced tree. Conversely, every
such refinement computes the same function by associativity.

## Deterministic verification

Construct a live point locally from the candidate. Give the root any
target different from its offset. At each gate with target $t$, split
$p=t-c\ne0$ as $u\cdot(p/u)$. Among the 15 nonzero choices for $u$,
avoid the left child's offset if internal and avoid a right value equal
to the right child's offset if internal. Each condition excludes at most
one choice. Take the first allowed choice in a fixed field ordering and
recurse. Leaf targets are the input coordinates. All nonroot values are
nonzero, so the point is live.

Compare the oracle and candidate on the base, singles and pairs. Agreement
makes this point live for the oracle as well. The theorem forces identical
flattened trees. A mismatch is a counterexample. At 128 inputs the full
check takes **8,257 calls**. It can replace the probabilistic acceptance
test in [[Recovering unbalanced product trees]] without assuming anything
about how a candidate was found. R29 itself still uses its original checks.

The promise matters. Outside this class, adding
$\prod_{i=1}^3(x_i-a_i)$ to the candidate at base $a$ preserves all probes
for $n\ge3$ while changing the function.

## Finding a point without a candidate

Fix any two distinct nonzero field elements. Every subtree can attain
at least two nonzero values with all its descendants nonzero using only
these two leaf choices. This holds for leaves. For the inductive step,
choose two attainable values per child independently. Their four products
include at least three distinct values. Otherwise the two-element set of
right values would be invariant under multiplication by the ratio of the
two left values. This nonidentity ratio would swap them and square to one,
impossible in characteristic two since $(r-1)^2=0$ implies $r=1$.
Adding the offset loses at most one value to zero.

Consequently scanning the two-choice grid for a live point always succeeds.
This gives a deterministic reconstruction bound of
$(n+1)2^n+\binom n2$ calls. The exponential search bound leaves open
how efficiently one can find a live point without a candidate.
