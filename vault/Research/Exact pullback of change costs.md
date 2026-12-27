#theorem #categorical #comparison

> A cost can always travel backwards by precomposition with a forward difference.
> The change map at a base is additive if and only if all pulled-back trace
> observables admit vector representatives there.

> Lean: `lean/FiniteFields/ReverseCost.lean`, namespace `FiniteFields.ReverseCost`.
> mathlib: [HasFDerivAt.comp](https://leanprover-community.github.io/mathlib4_docs/Mathlib/Analysis/Calculus/FDeriv/Comp.html#HasFDerivAt.comp).
> Literature: Alvarez-Picallo and Lemay, [Proposition 5.3](https://arxiv.org/pdf/2011.12600),
> and Cockett et al., [Definition 13](https://arxiv.org/pdf/1910.07065).
> Internal: [[Functions over a finite field form a Cartesian difference category]],
> `research/finite_learning/r15_protocol.md`.

The R19 search of pinned mathlib and CombinatorialGames found no reverse
difference or reverse differential category declaration. A GitHub web search
found no matching Lean implementation. The R6 library candidate for the
forward theory remains a separate dependency decision.

## What travels backwards?

Proposition 5.3 gives the forward difference on abelian groups with arbitrary maps.
Write $D_x f(h)=f(x+h)-f(x)$. The R15 construction sends an output cost $c$ to
$B_f(x,c)=c\circ D_x f$. Its Lean definition agrees with R6 by `pull_diff`.

```lean
def pull [Add A] [Sub B] (f : A → B) (x : A) (c : B → V) (h : A) : V :=
  c (f (x + h) - f x)
```

No structure on $V$ is needed. Identity returns $c$, copying returns $h\mapsto c(h,h)$
even for joint costs, and composition gives $B_f(x,B_g(f(x),c))$ for $g\circ f$.
Only the intermediate wire needs abelian group cancellation in `pull_comp`.
For a list of observations, seed each occurrence with $d\mapsto L(f(p,x_i)+d,y_i)$.
Then `batch` gives
$$
\sum_i B_f((p,x_i),c_i)(u,0)=\sum_i L(f(p+u,x_i),y_i).
$$
An additive monoid suffices for the ordered list sum. Ranking candidates is a separate
operation. Natural-number errors can have positive cost at zero change.

## A proposed exactness axiom

Definition 13 concerns reverse **differential** categories. Its reverse map has type
$A\times B\to A$. Our costs instead give $A\times(B\to V)\to(A\to V)$.
The analogue of RD.2 holds pointwise (`cost_add`, `cost_zero`). The analogue
of RD.1 for arbitrary costs fails even for the zero map with constant cost one
in $\mathbb N$. Its pullback is one, while adding two such pullbacks gives two
even though the two zero maps still sum to zero. Neither paper supplies the following
extra requirement for finite changes.

On finite powers of $K$, require a representative $r_x(y)$ for every prime-field
trace observable, with
$$
\langle D_x f(h),y\rangle=\langle h,r_x(y)\rangle.
$$
This criterion is necessary and sufficient for the proposed vector representation
(`represented_iff`). Subtract the equations for two changes from the equation for
their sum. Separation forces additivity of $D_x f$. Conversely use its R6 adjoint.
One base already suffices for global affineness. If $D_x f=d$ is additive,
substituting $h=u-x$ gives $f(u)=f(x)+d(u)-d(x)=f(0)+d(u)$.
For additive $f$, `trace_pull` gives $r_x=f^\dagger$ independently of $x$.
Uniqueness, identity, reversed composition and involution follow from R6
(`form_nondegenerate`, `adjoint_id`, `adjoint_comp`, `adjoint_adjoint`).

For a $K$-linear scalar observable $l$, `field_pull` tests the result against
every $a\in K$ by $\operatorname{Tr}(B_f(x,l)(h)a)$. This equals the pairing of
$h$ with $(l\circ f)^\dagger(a)$, viewing a scalar as a one-coordinate vector.
These tests determine the scalar by trace nondegeneracy (R6). Additivity of
$f$ alone need not preserve $K$-linearity.

### Proposed laws on the additive fragment

Take R6 differences and require exact representation, additivity in both
the map and the reverse input separately, identity, reversed composition,
involution and the product rule below. These are our proposed first-order
laws for additive maps. The adjoint satisfies exactness by `trace_pull`,
addition of maps by `adjoint_add`, and addition of inputs by its
`AddMonoidHom` type. Preservation of zero maps follows by cancellation
from $0+0=0$. The three dagger laws were cited above.

Use the sum pairing on a product (concatenate coordinates). For a pair
$(f,g)$ and reverse input $(y,z)$, bilinearity gives
$$
\langle(fh,gh),(y,z)\rangle
=\langle h,f^\dagger y\rangle+\langle h,g^\dagger z\rangle
=\langle h,f^\dagger y+g^\dagger z\rangle.
$$
Separation gives the product rule. In particular copying reverses to sum,
and each projection reverses to insertion with zero in the other slot
by pairing against an arbitrary input pair. This argument uses ordinary
products of groups. Bundling their closure in Lean remains R6b.

### Obstruction on all functions

Multiplication at zero takes both basis changes to zero and their sum to one
(`mul_failure`, `no_additive_pull`). `mul_not_represented` applies
`represented_iff` directly to multiplication from $K^2$ to $K^1$. In particular over $\mathbb F_2$ the identity
observable already witnesses failure. Thus the proposed axiom rules out a reverse
structure of this kind on **all** functions, even allowing nonlinear $r_x$.
This does not classify other possible reverse axioms or establish RD.1–RD.7.

## Real comparison

For $J=Df(x)$ and the covector $L=Dc(0)$ in ordinary real calculus, the derivative
of $h\mapsto c(f(x+h)-f(x))$ at zero is $L\circ J$ (`real_transpose`).
Translation has derivative identity and subtraction of the base value contributes
zero. In finite Euclidean coordinates the $i$th component is
$L(J e_i)=\sum_j J_{ji}L_j$, giving $J^\mathsf{T}\nabla c(0)$.
Differentiability at those two points suffices. This statement concerns the derivative
of a real cost, separate from exact scoring in a finite field.
