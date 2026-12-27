# R15 · Learning from finite changes

Given a labelled training batch, which allowed parameter change minimizes the
number of errors after the move? This protocol defines the reference answer
against which R16–R18 can check implementations and measure work.

## Types and decision rule

Use the finite difference from [R6](../../vault/Research/Functions%20over%20a%20finite%20field%20form%20a%20Cartesian%20difference%20category.md)
(Alvarez-Picallo and Lemay, Proposition 5.3). Wire bundles are finite powers
of a common field $F=\mathbb F_q$, initially of characteristic two. Only
their additive abelian groups are needed for the identities below.

- The model is any function $f:P\times X\to Y$. Its current parameters are
  $p\in P$. A batch $D$ is a finite list of pairs $(x_i,y_i)\in X\times Y$.
  Each occurrence counts once. Keep the same batch and base point for all candidates.
- The search policy supplies an ordered list $U(p)$ of distinct changes in
  $P$, starting with zero. For coordinate search append $a e_j$ in increasing
  coordinate order, then increasing nonzero field encoding within each coordinate.
  A shared parameter has one coordinate regardless of its number of uses.
- Loss $L:Y\times Y\to V$ takes values in an ordered commutative additive
  monoid with monotone addition. Start with $V=\mathbb N$ and
  $L(b,y)=[b\ne y]$ for the whole output. Sum in $V$, so two errors count
  as two even in characteristic two. The empty sum is zero.
- Return the first candidate attaining the least total. Thus a tie with
  staying put leaves $p$ unchanged, including on an empty batch. For a future
  partial order, discard strictly dominated totals after aggregation and
  retain the first candidate per equal total. If several incomparable minima
  remain, report them all and leave $p$ unchanged pending a selection policy.

## Exact calculation

For $g:A\to B$, base $a\in A$ and change cost $c:B\to V$, define

$$
\Delta g_a(h)=g(a+h)-g(a),\qquad
B_g:A\times(B\to V)\to(A\to V),\qquad
B_g(a,c)(h)=c(\Delta g_a(h)).
$$

Cache $b_i=f(p,x_i)$ and seed $c_i(d)=L(b_i+d,y_i)$. Score only
parameter changes, keeping inputs fixed. Cancellation gives the oracle

$$
S(u)=\sum_i B_f((p,x_i),c_i)((u,0))
=\sum_i L(b_i+f(p+u,x_i)-b_i,y_i)
=\sum_i L(f(p+u,x_i),y_i).
$$

In particular $S(0)$ is the current error count. Costs are absolute, so
even the zero change can have positive cost. No subtraction in $V$ is needed.

## Wiring rules and hand checks

All numerical examples use $F=\mathbb F_2$.

**Composition.** For $r:B\to C$, the intermediate base is $g(a)$.
Since $g(a)+\Delta g_a(h)=g(a+h)$, substitution gives
$B_{r\circ g}(a,c)=B_g(a,B_r(g(a),c))$.
Take $g(t)=(t,1+t)$ and $r(v,w)=vw$. At $a=0$, $h=1$ the pair
moves from $(0,1)$ to $(1,0)$. The inner cost function on pair changes
is $(s,t)\mapsto c(s(1+t))$. At $(1,1)$ this gives $c(0)$,
agreeing with both products being zero.

**Pairing and copying.** For $g:A\to B$, $s:A\to C$ and a joint
cost $c:B\times C\to V$, the pair costs
$c(\Delta g_a(h),\Delta s_a(h))$. The two changes above are both one.
Taking both maps to be identity gives the copy rule $c(h,h)$.
Follow the copy by addition $z+z$ with target zero. The joint cost is
$c(v,w)=[v+w\ne0]$ at either base.

| Change | (0,0) | (1,0) | (0,1) | (1,1) |
|---|---:|---:|---:|---:|
| Errors | 0 | 1 | 1 | 0 |

Adding the isolated costs predicts two errors for a flip. The legal
simultaneous flip costs zero because $h+h=0$ in every field of characteristic two.

**Shared bias.** Take $f(p,x)=(x+p)(1+p)$ at $p=0$. Both branches
change by $u$, so the product changes by $xu+u+u^2=xu$ over this field.
The base prediction is $x$. For $u=1$ both new predictions are zero.

| Example | Seed | Cost at 0 | Cost at 1 |
|---|---|---:|---:|
| (0,0) | $[d\ne0]$ | 0 | 0 |
| (1,0) | $[1+d\ne0]$ | 1 | 0 |
| Total | | 1 | 0 |

The selected move is one. Repeating the second example gives totals
$(2,0)$. Replacing that extra occurrence with $(1,1)$ gives $(1,1)$
and selects zero.

## Work and claims to test

A closure for $B_g$ may recompute $g(a+h)$ on every call. With the base
cached, each query still pays for that evaluation, subtraction and the
downstream cost. For $n$ examples and $m$ candidates, direct scoring
uses $nm$ model evaluations from scratch, or $n$ base evaluations and
$n(m-1)$ further evaluations reusing zero. Each score needs $n$ loss
terms. Streaming candidates needs no dense change table.

A dense cost table at a fixed base on $k$ scalar wires stores $q^k$
values. Filling it by enumeration pays for $q^k$ queries before reuse.
With a packed index, lookup takes one array access plus index formation.
Two bundles of widths $j,k$ can require $q^{j+k}$ joint entries, even if
only a diagonal is queried. Sum entries across tables kept live at once.
Rebuild when the base or downstream cost changes unless reuse is justified.

1. Exhaust tiny models, bases and candidates. Compare every score with fresh
   forward evaluation, then compare selected moves. Include empty and repeated
   batches, ties, nonzero baseline loss and all hand checks above.
2. Compare composed, paired and shared computations with direct joint changes.
   Require both diagonal copy costs to vanish for the addition regression.
3. Check closure and table answers entry by entry. Count evaluations, entries,
   peak bytes, construction time and query time separately. Test whether any
   reuse reduces total time at equal candidate coverage.
4. Treat cheaper move selection and improved held-out accuracy as open
   hypotheses. Compare under matched budgets and splits in the later pilot.
