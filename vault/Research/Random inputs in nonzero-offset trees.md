#theorem #proof #characteristic-2

> Under independent uniform inputs, each subtree takes each field value
> with probability at least $1/20$. This bound is independent of depth.

> Model from [[Recovering unbalanced product trees]]. The proof below
> uses independence of disjoint sets of leaves.

## R32 · A uniform lower bound

Every gate computes $LR+c$ over $\mathbb F_{16}$ with $c\ne0$.
Each variable appears once. Inductively every atom has mass at least
$b=1/20$ and the zero atom has mass at most $1/8$. Uniform leaves satisfy both.

Let $x,y$ be the child zero masses. The product is zero with probability
$x+y-xy\ge b$. For any nonzero target $t$, sum
$P(L=u)P(R=t/u)$ over the 15 nonzero $u$. Write each mass as $b$
plus a nonnegative remainder. The remainder vectors have sums
$1-x-15b$ and $1-y-15b$. Their dot product lies between zero and the
product of these sums. Consequently

$$
b(2-x-y-15b)\le P(LR=t)\le
b(2-x-y-15b)+(1-x-15b)(1-y-15b).
$$

The lower expression is smallest at $x=y=1/8$, giving $1/20$.
The upper expression is largest at $x=y=b$, giving $39/400$.
Translation preserves the lower bound. Since the offset is nonzero,
the new zero mass comes from a nonzero product and is at most $39/400<1/8$.

In particular no single value has probability above $1-15b=1/4$.
[[Learning product trees with nonzero offsets]] uses this for one
subtree at a time. It does not require simultaneous nonvanishing.
