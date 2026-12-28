#theorem #proof #characteristic-2

> Even with a known layout, finding a live point or learning the exact
> function can require exponentially many evaluations. The lower bound
> also applies to randomized learners with constant success probability.

> Model and upper bounds from [[Certifying read-once product trees]].
> The counting proof below uses only the gate rule and field arithmetic.

## R31 · A known layout with hidden offsets

Take $n=2m$ with $m\ge2$. Reveal the pairs of leaves, the whole binary
layout above them and every upper offset, all zero. Only the $m$ pair
offsets $c_j\in\mathbb F_{16}$ remain hidden. The oracle returns

$$
f_c(x)=\prod_{j=1}^m (x_{2j-1}x_{2j}+c_j).
$$

A query may use any field elements and may depend on all earlier answers.
For each fixed input, exactly $15^m$ of the $16^m$ offset vectors give
a nonzero answer. Each pair product excludes exactly one offset.
A live point must give a nonzero answer **in this family**. If one factor
vanishes, changing a leaf in another pair leaves the output zero.
Conversely a nonzero answer with all coordinates nonzero implies liveness,
since each first difference is the partner coordinate times the other
factors. Such points exist by choosing each pair as $(1,t_j)$ with
$t_j$ different from zero and $c_j$.

## How much can adaptive queries reveal?

Fix the learner's random coins and follow the queries it asks when every
answer is zero. Stop at its output or the budget of $q$ calls. If this
history becomes impossible, the queries already cover all offsets.
Every first nonzero answer must occur at one of these fixed queries.
Their union covers at most $q15^m$ offset vectors, even granting perfect
success after that first hit.

On the remaining vectors the learner has only one guess. A guessed point
can be live for at most $15^m$ vectors. A guessed function can be correct
for at most one. Indeed, if $c_j\ne d_j$, set pair $j$ to $(1,c_j)$
and every other pair to $(1,t_k)$ with $t_k\ne d_k$. Then $f_c=0$
and $f_d\ne0$ by characteristic two.

Divide by $16^m$ and average over the coins. For uniform independent
offsets the two success probabilities satisfy

$$
P_{\rm live}\le(q+1)(15/16)^m,\qquad
P_{\rm exact}\le q(15/16)^m+16^{-m}.
$$

Any success guarantee $p$ on every tree also holds on average. Thus even
returning an untested live point requires $q\ge p(16/15)^m-1$.
For guaranteed success at 512 inputs this means at least **14,974,531**
queries, from $\lceil16^{256}/15^{256}\rceil-1$. Exact function recovery
has its own bound even if the learner never seeks a live point.

## Scope

Together with R30's two-choice grid this puts worst-case deterministic
query complexity at $2^{\Theta(n)}$ for both tasks. For odd widths append
one leaf by multiplying the output by that variable. A zero pair still
blocks liveness, the hit count can only decrease, and setting the new
leaf to one preserves distinguishability.

R30's quadratic check starts with a candidate. The lower bound concerns
learning from scratch. The upper gates here all multiply without offsets,
so the proof does not cover [[Learning product trees with nonzero offsets]].
The sampled trees in [[Recovering unbalanced product trees]] follow
different distributions.
