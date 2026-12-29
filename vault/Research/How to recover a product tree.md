#overview #algorithm #characteristic-2

> Start with targeted sampling and certify the proposed tree. In the
> worked example, 171 calls find a candidate and 94 prove it correct.
> If discovery fails, an exact learner can still recover the tree.

> Julia: [combined learner](https://github.com/MathStruct/FiniteFields/blob/dev-danielb/research/finite_learning/r63_experiment.jl), [R37 baseline](https://github.com/MathStruct/FiniteFields/blob/dev-danielb/research/finite_learning/r37_experiment.jl), [direct recovery](https://github.com/MathStruct/FiniteFields/blob/dev-danielb/research/finite_learning/r58_experiment.jl), [example generator](https://github.com/MathStruct/FiniteFields/blob/dev-danielb/research/finite_learning/r45_experiment.jl).
> Proofs: [[Linear certificates for product trees]] and [[Learning product trees with nonzero offsets]].

## When does this work?

You can choose an input and read the exact output. The hidden function is a
binary tree over $\mathbb F_{16}$. Each labelled input appears once. Each
gate multiplies its children and adds a nonzero constant. The goal is to
recover both the grouping and the constants, up to swapping children.

The ability to choose inputs matters. Consider
$$
f(a,b,c,d)=(ab+u)(cd+v)+w.
$$
Add one to $a$ and subtract the original answer. The difference is
$b(cd+v)$. If $cd+v=0$, both $a$ and $b$ look irrelevant at this point.
Trying another point can reveal them. A fixed table of examples may
contain neither the original point nor its one-coordinate neighbor.
See [[What scales in finite-field learning]] for the fixed-data setting.

## Three steps with different guarantees

1. **Find a candidate.** At three starting points, measure the output
   and all single-coordinate differences. As the learner groups leaves,
   it can often measure a whole subtree through one leaf. In the example,
   dividing the difference for $a$ by $b$ when $b\ne0$ gives the multiplier
   of $ab+u$. [[Targeted sampling for product trees]] caches these probes
   and requests more as needed, up to 24 points. A wrong grouping can
   mislead this step.
2. **Check the candidate.** Choose a point where every single difference
   of the candidate is nonzero. Compare the output, all singles and
   $2n-3$ selected double changes. For the example, use $ab,cd,ac,bc,ad$,
   where each pair means adding one to both inputs. That makes ten calls
   including the base and singles. The [[Linear certificates for product trees|certificate proof]]
   explains why agreement forces the tree under the stated promise.
3. **Recover from failure.** If the proposal is missing or fails a check,
   R63 calls R58. Like R33, it grows a set of leaves whose differences are
   simultaneously nonzero, then reconstructs from pair differences.
   [[Learning product trees with nonzero offsets]] proves almost sure
   termination and an expected $O(n^3)$ oracle cost for R33.
   The $3n-2$ bound covers just the successful certificate.

## Run both routes

From `research/finite_learning`, start `julia --project=.` with Julia 1.13.1.
Only the example and its assertions need access to the hidden tree.

```julia
include("r63_experiment.jl")
n = 32
a = teacher45(Xoshiro(6001), n, 4)
f = x -> eval26(a, x)
r = learn63(f, n, Xoshiro(16001))
@assert canonical26(r.tree) == canonical26(a)
@show r.discovery r.certificate r.fallback r.calls
s = learn58(f, n, Xoshiro(16001), n)
@assert canonical26(s.tree) == canonical26(a)
@show s.calls
```

Here R63 spends 265 calls with zero fallback calls. R58 starts from
scratch and spends 1,402. The last argument of `learn58` allows up to
$n$ partner trials. This second invocation is a separate comparison.
R63 only invokes R58 if discovery or verification fails.

## Which results should guide a choice?

- **Start with R63 on trees with paired side branches.** [[Combining targeted discovery and exact recovery]]
  found fewer calls on all 33 fallback cases and ties on the other 21.
  With the local evaluator, [[Timing the combined product tree learner]]
  found a median paired time reduction of 48.55% on those 33 cases.
  The other 21 showed little median change.
  R37 retains its original R33 fallback for comparison.
- **Look at how the blocks connect.** In [[Branching and product tree recovery]],
  the same four-leaf blocks formed either a long spine or a balanced tree.
  At 512 and 768 leaves, every spine needed fallback and R63 ran faster
  on all twelve. Every balanced tree passed certification directly.
  [[Discovery along a product tree spine]] found that every fresh tree
  with at most 12 blocks passed in the tested grid. At 24 blocks only
  5 of 12 passed. Keep exact recovery available.
- **On easy trees discovery can suffice.** All 100 random and comb trials in [[Targeted sampling for product trees]]
  passed verification without fallback. At 512 leaves median totals were
  6,230 calls on random trees and 4,611 on combs.
- **Watch the fallback counter on trees with paired side branches.**
  Even extending discovery to 96 points left 82 of 300 cases needing
  exact recovery in [[Growing the sample budget for product trees]].
  The benefit concentrated in sparsely paired trees.
- **For direct recovery at 512 leaves, try R58 with all partners.**
  On those 82 selected cases, [[Wider partner search for product trees]]
  cut calls by 46.14% versus a cap of 16. In [[Timing wider partner searches for product trees]]
  all 12 fresh 512-leaf cases ran faster with all partners, but only
  six of twelve did at 256. [[Capturing the mixed derivative by value]]
  then reduced median paired recovery time by 48.20% at 512 versus R57
  without changing the search. These comparisons have different baselines.
- **Separate teacher cost from learner cost.** [[Reusing product tree evaluation storage]]
  eliminated measured batch allocations but slowed some trees.
  [[Bounded lookahead for product trees]] tests whether moving independent
  work earlier helps when the learner asks exactly the same questions.

These experiments assume noiseless answers. They provide no accuracy
guarantee for noisy data, repeated variables or arbitrary circuits.
