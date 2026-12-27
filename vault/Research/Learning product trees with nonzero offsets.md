#algorithm #theorem #proof #characteristic-2

> With every gate offset nonzero, a randomized learner recovers the
> exact labelled tree in expected $O(n^3)$ evaluations. It always
> returns a correct answer when it terminates and terminates almost surely.

> Proof below uses [[Random inputs in nonzero-offset trees]] and the
> sibling and target constructions in [[Certifying read-once product trees]].

## R32 · Grow the set of live variables

Assume a noiseless evaluation oracle for a full binary tree on $n\ge2$
distinct labelled inputs over $\mathbb F_{16}$ with gates $LR+c$,
$c\ne0$. Child order is immaterial. Write $D_i$ for the difference
when adding one to coordinate $i$. Multiaffinity makes this the formal
partial derivative.

Maintain a point and a set $A$ of leaves with $D_i f\ne0$ for every
$i\in A$. Start anywhere with $A$ empty. Other leaves may also be live.
At each stage grow $A$ by one. Once all leaves are live, R30 recovers
the whole tree. No internal edge disappears because all offsets are nonzero.

## Find a coordinate that matters

Record the output and the first differences on $A$. Resample every
coordinate outside $A$ independently and uniformly over the full field.
Retry from the original point until this record changes.

For empty $A$ the chance of matching the output is at most $1/4$ by
[[Random inputs in nonzero-offset trees]]. Otherwise choose an outside
leaf and ascend to its first ancestor meeting $A$. The child on the
chosen side is an entirely resampled subtree $B$. For any active leaf
in the opposite child, its derivative is the value of $B$ times a factor
independent of $B$. Conditional on all other inputs, matching the old
nonzero derivative requires at most one value of $B$. Thus each trial
succeeds with probability at least $3/4$.

Walk from the old point toward the successful sample, replacing one
outside coordinate at a time. Stop **before** the first step changing
the record. All active derivatives are still nonzero there. Call the
coordinate of that step $j$. Divide the record change by the nonzero
coordinate increment to obtain $D_j f$ and all $D_iD_j f$ for $i\in A$.
If $D_j f\ne0$, add $j$ immediately.

## When only a derivative changed

Here $A$ is nonempty. At the first ancestor of $j$ meeting $A$, write
the gate as $BH+c$, where $B$ contains $j$ and no active leaf. Let
$S$ be the active leaves in $H$. Freeze all outside coordinates at
the point before the step. The scale $s$ above this gate and $B$ itself
are nonzero because the leaves in $S$ are live. We have

$$
D_j f=s(D_j B)H.
$$

Some mixed difference is nonzero, so $D_j B\ne0$ since $B$ involves
no active variable. Hence $H=0$. Differentiating the display shows that
the nonzero mixed differences identify **exactly** $S$. Outside $S$
the factor $H$ remains zero, and inside $S$ each $D_i H$ is nonzero
by liveness. It suffices to change $H$ while keeping all of $A$ live,
since their liveness keeps $s$ nonzero.

## Retarget the active tree

Restrict the oracle to $A$. Every gate with just one active branch acts
as an invertible affine map on that branch, since its frozen sibling
is nonzero by liveness. Contract these unary paths. The result has
shifted leaves $x_i+d_i$, ordinary product-plus-offset gates and a final
map $az+b$ with $a\ne0$. Indeed at a branching gate the two child
multipliers factor out of the product, and the remaining additive
constant can be absorbed as a shift. Choose the root gate offset zero
by putting its constant in the final map.

This normalized restriction is recoverable at the current point.
For one active leaf use $z=x_i$ and read off the affine map directly.
Otherwise R30's pair labels and sibling proof apply unchanged since a
shifted leaf has derivative one and the root scale is now $a$.
At each merge with scales $u,v$ and label $C$, the child values are
$C/u,C/v$ and the parent scale is $uv/C$. Subtract the known input
from each recovered leaf value to obtain its shift. Recover internal
offsets as in R30, read $a$ from the final scale and subtract $az$
from the observed output to obtain $b$.

In the contracted binary tree $S$ is a subtree, and $H$ is an invertible
affine function of its normalized value. This follows by following the
unary path from its highest active branching node or its sole leaf.
Flattening zero offsets can hide the subtree boundary. In that case
$S$ is a union of whole children of one flattened node, because only
adjacent products were combined. Regroup those children first with
zero offsets. Their product equals the original grouped value by
associativity. Thus one can exhibit the required node using $S$ alone.

Use R30's top-down target construction on this refinement, requiring
the node for $S$ to take a value different from its current one.
If it is the root, choose a new nonzero target avoiding its offset
when internal. Otherwise, when splitting its parent's nonzero product,
the extra exclusion rules out at most one of 15 choices in addition
to the two possible child-offset exclusions. At leaves subtract their
shifts to obtain inputs. All nonroot values are nonzero, so all active
leaves stay live. The value of $H$ has changed from zero, making $j$
live as well. Add it to $A$.

## Cost and scope

Each record costs $|A|+1$ calls. The expected number of random endpoints
is at most $4/3$ per stage. The walk checks at most $n-|A|$ steps.
Retargeting needs at most a quadratic probe set per stage, with all
target choices made locally. Summing over $n$ stages and including the
final R30 probes gives expected $O(n^3)$ calls and polynomial expected
computation using direct sibling comparisons. The geometric retry bound
gives almost sure termination. This leaves an explicit deterministic polynomial-time
construction open.

[[Query lower bounds for product trees]] allows zero offsets, which
break the sampling induction. R32 is a proof for the restricted class.
The measurements in [[Recovering unbalanced product trees]] concern a
different learner.
