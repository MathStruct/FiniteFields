# R13 • Active learning over the subfield lattice

Run from the repository root with Julia 1.13.1.

```sh
julia --project=research/finite_learning research/finite_learning/test_r13.jl
julia --project=research/finite_learning research/finite_learning/r13_experiment.jl
```

[Budget summary](results/r13_summary.md) · [Individual steps](results/r13.csv)

## Design

Use R10 setup A on GF(16) so the learner can enumerate the entire class.
The field size differs from R10's 12 and 16 bit runs. Enumerating quadratic
fractions costs order q⁶ table entries for q inputs. The results address this
small field only. For each family draw ten R10 parameter tuples per sampling
degree d = 1, 2, 4 with replacement. Repeats are possible. Use the same target
and shuffled tie order across policies and visibility conditions. The order
depends on seed and ambient degree only. Each new input costs one label.

Each row of the candidate table represents a reduced fraction with monic
denominator. The 3,840 Möbius maps have form a/(x+b)+c with a nonzero and
value c at b. The 921,600 quadratic fractions have numerator and denominator
of degree two and value zero at denominator roots. For P + aQ = sx+t with a
the leading numerator coefficient and Q = x²+vx+u, reject t²+vts+us² = 0.
For nonzero s this tests Q(t/s) = 0. For zero s it rejects zero remainder.

The smallest coefficient degree h is the lcm of element degrees of the
normalized coefficients. Known trials supply h. Hidden trials start with
all divisors of four. After each label retain exactly the matching rows
and use their distinct minimal degrees for the next query.

- Random takes the next input in the permutation.
- Fresh maximizes the number of candidate degrees gaining a new full orbit
  under x ↦ x^(2^degree), then total new orbit points.
- Adaptive maximizes ordered pairs of survivors predicting different values,
  breaking ties by the fresh rule.
- Control maximizes the number of degrees revisiting an orbit, breaking ties
  by the fresh rule. For degree four all orbits are singletons.

## Reading the CSV

Input is the stored bit pattern. At each prefix R9 tries the surviving degrees
in ascending order. Accept only the target shape, a surviving coefficient degree
and agreement on every label under R10's pole rule. Scope zero means abstention,
with missing errors and false exact and degree flags. Cert is R9's certificate
within scope. Unique_fit means a singleton across the entire remaining table.
R9 may abstain even then. Exact checks all 16 outputs. Degree_ok compares the
returned minimal degree to h. Errors split by true pole status. Mass counts
distinct points in the true h-orbits of regular queries. These truth-based
metrics never enter the policy. Online microseconds cover selection, filtering
and fitting after warmup, excluding initialization, table construction and
scoring. The summary codes unreached thresholds as 11. All trials reached
both thresholds by ten queries in this run.
