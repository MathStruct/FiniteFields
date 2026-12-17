# R10 • Recovery over the subfield lattice

Run `julia -t 8 --project=research/finite_learning research/finite_learning/r6_experiment.jl`.
The CSV holds ten seeded trials per cell. Each trial shares a target and nested uniform
samples without replacement across learners at m = 2, 4, …, 256. The table gives the
first tested m with at least five or nine exhaustive successes, respectively. A dash
means the threshold was never reached. Rates can fall again. Fit counts agreement on
the sample, exact counts agreement on the entire field including poles. Times measure
learner calls after warmup under concurrent load, excluding scoring and target generation.

- A uses Möbius networks (nonzero scales) and reduced quadratic fractions (monic
  denominator). At a pole the former return the outer shift and the latter return zero.
- B uses two affine layers, each followed by inversion fixing zero. Structured layers
  use nonzero scalar multipliers and shifts over GF(2^d). Generic layers use invertible
  binary matrices and arbitrary shifts. For generic targets d indexes the fixed solver
  and trial block only. In other rows d is the sampling field, possibly larger than needed.
- Poly uses unique polynomial SRM of degree one for Möbius and two otherwise.
  Fixed uses rational_solve at d, accepting uncertified answers too. Lattice uses
  certified rational_srm_solve. Both use pole clearing with equal numerator and
  denominator bounds matching the polynomial degree. The CSV records returned degree
  h (zero for abstention or ES). A certificate within a class need not imply exact prediction.
- ES uses R11 Hamming loss, 16 offspring, neutral acceptance and up to 1024 offspring
  per fit. It searches the target architecture over the ambient field, mutating each
  parameter bit independently at the reciprocal of the total bit count. Initial parameters
  repeat across sample sizes. Mutations need not preserve invertibility.
- Corrected uses the same lattice fit on structured B with one extra prediction rule.
  Writing u for the first affine output, the network agrees with u/(c + bu) away
  from u = 0 under zero-at-pole evaluation. At zero it returns inverse(b) for b nonzero,
  the ratio of the two linear leading coefficients. For b = 0 the affine formula holds
  everywhere. The CSV flags samples containing this exceptional input. Correction only
  affects prediction, so training on the exception can still disrupt fitting.
