# R14 • Implicit relation learning and branch sampling

Status: approved 2026-12-26. First run completed 2026-12-27. See [measurements](results/r14_summary.md).

Reproduce with

```sh
julia -t 8 --project=research/finite_learning research/finite_learning/r14_experiment.jl
```

## 1. Question

Can a learner recover a relation rather than a directed function, answer queries in either
direction, and generate points from every branch? The primary comparison is relation SRM against
directed polynomial SRM on the same observations. A same-coefficients single-root ablation
separates the effect of learning from the effect of collapsing the query to one answer.

This experiment concerns implicit direction and generative sampling. It does not concern
intractable normalisation: on these small fields the exact relation and its uniform distribution
are enumerable oracles.

## 2. Exact model

For $F=\mathbb F_{2^n}$, use the normalized Artin-Schreier relation

$$
r_{b,c}(x,y)=y^2+y+bx+c=0,\qquad b\ne0.
$$

The coefficient of $y^2+y$ is fixed to one. General nonzero coefficients can be normalized by
scaling the whole equation, but that generalization is outside the first run.

For fixed $x$, put $t=bx+c$. The Artin-Schreier criterion gives:

- $\operatorname{Tr}_{F/\mathbb F_2}(t)=1$: no root $y$;
- $\operatorname{Tr}_{F/\mathbb F_2}(t)=0$: exactly two roots, $y_0$ and $y_0+1$.

For fixed $y$, the inverse query is unique:

$$
x=\frac{y^2+y+c}{b}.
$$

Every observation $(x_i,y_i)$ on the relation gives a linear equation in the two unknown
coefficients:

$$
b x_i+c=y_i^2+y_i.
$$

Thus the existing subfield solver applies without a new algebraic decoder. For two distinct
full-field inputs $x_1\ne x_2$, the matrix with rows $(x_i,1)$ is invertible, so the fixed
full-field solver should recover $(b,c)$ from two observations. SRM thresholds with hidden $d$
are measurements, not assumptions.

## 3. Core Julia design

Add `research/finite_learning/ArtinSchreierRelation.jl` after the tests in `test_r14.jl` exist.
Use the current public APIs `elements(F)`, `field_trace`, `minimal_degree`,
`SubfieldLattice.random_over`, `subfield_solve`, `fixed_solve` and `srm`.

The intended core is:

```julia
struct ASRelation{F}
    b::F
    c::F
end

residual(R::ASRelation{F}, x::F, y::F) where {F} = y * y + y + R.b * x + R.c

forward_roots(R::ASRelation{F}, x::F) where {F} =
    [y for y in elements(F) if iszero(residual(R, x, y))]

inverse_image(R::ASRelation{F}, y::F) where {F} = (y * y + y + R.c) / R.b

relation_points(R::ASRelation{F}) where {F} =
    [(x, y) for x in elements(F) for y in forward_roots(R, x)]

function training_system(xs, ys)
    V = hcat(xs, ones(eltype(xs), length(xs)))
    z = ys .* ys .+ ys
    return V, z
end

function learn_relation(xs, ys, ::Type{F}) where {F}
    V, z = training_system(xs, ys)
    d, coeff = SubfieldLattice.srm(
        V, z, SubfieldLattice.divisors_of(degree(F)); unique = true)
    d == 0 && return nothing, 0
    return ASRelation(coeff[1], coeff[2]), d
end
```

`unique = true` is required for the primary SRM learner. Also run `unique = false` as a diagnostic,
because a smaller wrong class can be consistent while underdetermined.

Generate targets with `random_over(rng, F, d, 2)`, resampling while `b` is zero. Do not assume
that the sampled $d$ is the target's smallest class. Compute

```julia
d_true = lcm(minimal_degree(b), minimal_degree(c))
```

and compare the returned class with `d_true`.

## 4. Data regimes

For each target, construct the exhaustive oracle once:

```julia
points = relation_points(R)
roots_by_x = Dict(x => forward_roots(R, x) for x in elements(F))
support_x = [x for x in elements(F) if !isempty(roots_by_x[x])]
```

Use three regimes:

1. `:uniform`: sample relation pairs without replacement from `points`.
2. `:single_first`: sample distinct $x$ without replacement from `support_x` and retain the first
   root in `elements(F)` order.
3. `:single_random`: sample distinct $x$ without replacement from `support_x` and choose one root
   uniformly with the trial RNG.

Build one maximum-size pool per target and regime, then use nested prefixes for all learners.
Use $m\in\{1,2,4,8,16,32\}$, truncated to the pool length. Record the actual grid; small fields
cannot supply every $m$, especially for distinct-$x$ single-branch data.

Use ten seeded targets per $(F,d)$ cell. The same target, observations and prefixes must be shared
by every learner.

## 5. Learners and ablations

1. `relation_fixed`: `fixed_solve(V, z)` over the ambient field.
2. `relation_srm`: `srm(V, z, divisors_of(n); unique = true)`.
3. `relation_srm_loose`: the same with `unique = false`, reported separately.
4. `directed_r1`, `directed_r2`, `directed_r4`: directed polynomial SRM on $(x_i,y_i)$, using
   `monomials(1, r)`, `features(reshape(xs, :, 1), mons)` and the same subfield `srm` call.
   Record abstention separately from a wrong prediction.
5. `single_root`: an ablation, not an independent learner. Use the coefficients recovered by
   `relation_srm`, but answer a forward query with only the first predicted root. This verifies
   that the branch metrics detect query collapse independently of learning quality.

R11's evolution strategy is a secondary control for a later run. It is not needed for the first
R14 result.

## 6. Queries and generative sampler

For every learned relation, evaluate both polarities exhaustively:

- forward: compare `forward_roots(learned, x)` with `forward_roots(target, x)` for every $x$;
- inverse: compare `inverse_image(learned, y)` with the target inverse for every $y$.

For generation, use rejection sampling rather than sampling from the precomputed oracle:

1. draw $x$ uniformly from `elements(F)`;
2. compute $t=bx+c$ and reject when `!iszero(field_trace(t))`;
3. enumerate the two roots and choose one uniformly.

The exhaustive oracle remains the ground truth. This sampler tests the trace gate and branch
choice instead of merely copying `relation_points`.

## 7. Metrics

Exact model metrics, computed without sampling error:

- `fit`: every training observation satisfies the learned relation, or matches the directed
  prediction, as appropriate;
- `coefficient_exact`: learned $(b,c)$ equals the target pair;
- `exact_relation`: learned and target zero sets are equal over all of $F^2$;
- `forward_exact`: predicted and true root sets agree for every $x$;
- `inverse_exact`: predicted and true inverse images agree for every $y$;
- `branch_recall`: over inputs with two true roots, the mean fraction of true roots returned.
  A single-root predictor scores at most $1/2$ on these inputs;
- `returned_d` and `d_true`: recovered class and smallest target class;
- `seconds`: learner call time after warmup, excluding oracle construction and scoring.

Monte Carlo sampler diagnostics, labelled as such:

- generated support recall and precision against the true relation;
- empirical total variation from the exact uniform distribution on the true relation;
- per-input branch frequencies on two-root inputs.

Use a fixed draw budget and seed for every cell. Do not present empirical total variation as an
exact model metric.

Write `results/r14_rates.csv` with one row per target, regime, sample size and method. Write
`results/r14_summary.md` with $m_{50}$ and $m_{90}$ for exact relation recovery, forward exactness
and branch recall, plus runtimes and sampler diagnostics.

## 8. Tests to write first

Create `research/finite_learning/test_r14.jl` before the implementation:

1. Exhaustively check the trace criterion and the zero-or-two root count on `nim_field(4)` and
   `nim_field(6)` for every valid target and every $x$.
2. Check that two roots differ by `one(F)` and that `inverse_image` inverts every oracle point.
3. Check `training_system` against direct residual evaluation.
4. Check fixed full-field recovery from two distinct inputs, and record rank-deficient cases.
5. Check hidden-subfield SRM against `d_true = lcm(minimal_degree(b), minimal_degree(c))`,
   including targets whose sampled $d$ is not minimal.
6. For small targets, check that full-rank single-branch observations recover the complete zero
   set, including roots absent from training.
7. Check that `single_root` has branch recall at most $1/2$ on two-root inputs while the exact
   relation has recall $1$.
8. Check that every generated point has zero residual and that a fixed-seed small-field run
   covers the complete support.
9. Run JET on the hot solver and query paths. No new Python and no change to `checks.py`.

## 9. Acceptance and scope

The first run is complete when the tests pass and the summary reports, with counts rather than
only averages:

- whether single-branch data recover the unobserved branch;
- the exact-recovery thresholds for fixed and SRM relation learners;
- where directed polynomial learners abstain or fit one branch;
- whether the rejection sampler covers both branches with the expected frequencies.

Confirm or refute the primary expectation from the measurements. Do not claim a general implicit
generative learning theory from this normalized, noiseless, small-field experiment.

Out of scope for R14: general unnormalized coefficients, label noise, latent coordinates,
large-field scalability, and intractable normalisation. Each needs a separate follow-up row.

## 10. First run

Run `julia --project=research/finite_learning research/finite_learning/test_r14.jl`
from the repository root for the exhaustive checks. The experiment uses GF(16),
GF(64) and GF(256), each divisor of the field degree, and Xoshiro seed
`1400000 + 10000n + 100d + i` for replicate i from 1 through 10. The fixed
solver abstains on deficient rank and returns the ambient degree on success.
Zero slopes from SRM count as abstentions, retaining the attempted degree without retrying larger classes. Degree matches exclude abstentions.

The full-rank expectation held. With two distinct inputs, each of the fixed
and strict SRM learners recovered both branches in all 220 single-branch trials.
With uniform pairs, two of 110 prefixes repeated an input. Fixed abstained on
both, while strict SRM recovered both. At one observation strict SRM recovered
207 of 330 relations. These trials share targets across regimes.

The directed models fit 954 of 5490 prefixes and abstained on the remaining
4536. None recovered both branches. With exact coefficients the single-root
ablation always scored half recall. Across exact samplers, the first root
accounted for 225752 of 450560 draws (50.10%), close to the expected half.
See the [rates](results/r14_rates.csv) and [branch counts](results/r14_samples.csv).
