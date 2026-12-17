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

## Exhaustive recovery at 256 samples

- **mobius** — poly 0/110, fixed 110/110, lattice 110/110, es 0/110
- **quadratic** — poly 0/110, fixed 110/110, lattice 110/110, es 0/110
- **structured** — poly 22/110, fixed 22/110, lattice 22/110, es 0/110, corrected 106/110
- **generic** — poly 0/110, fixed 0/110, lattice 0/110, es 0/110

Training included the exceptional input in 4 of 4 corrected failures.

| n | d | target | learner | m50 | m90 | fit at 256 | exact at 256 | median μs at 256 |
|---|---|---|---|---|---|---|---|---|
| 12 | 1 | mobius | poly | — | — | 0 | 0 | 1140.8 |
| 12 | 1 | mobius | fixed | 2 | 2 | 10 | 10 | 624.0 |
| 12 | 1 | mobius | lattice | 2 | 2 | 10 | 10 | 588.3 |
| 12 | 1 | mobius | es | — | — | 0 | 0 | 3552.5 |
| 12 | 1 | quadratic | poly | — | — | 0 | 0 | 1949.5 |
| 12 | 1 | quadratic | fixed | 2 | 2 | 10 | 10 | 766.0 |
| 12 | 1 | quadratic | lattice | 2 | 2 | 10 | 10 | 737.3 |
| 12 | 1 | quadratic | es | — | — | 0 | 0 | 6375.0 |
| 12 | 1 | structured | poly | 2 | — | 5 | 5 | 992.5 |
| 12 | 1 | structured | fixed | 2 | — | 10 | 5 | 789.7 |
| 12 | 1 | structured | lattice | 2 | — | 10 | 5 | 750.0 |
| 12 | 1 | structured | es | — | — | 0 | 0 | 5041.3 |
| 12 | 1 | structured | corrected | 2 | 2 | 10 | 10 | 776.6 |
| 12 | 1 | generic | poly | — | — | 0 | 0 | 1944.1 |
| 12 | 1 | generic | fixed | — | — | 0 | 0 | 876.8 |
| 12 | 1 | generic | lattice | — | — | 0 | 0 | 33758.3 |
| 12 | 1 | generic | es | — | — | 0 | 0 | 9288.6 |
| 12 | 2 | mobius | poly | — | — | 0 | 0 | 1173.0 |
| 12 | 2 | mobius | fixed | 2 | 2 | 10 | 10 | 610.6 |
| 12 | 2 | mobius | lattice | 2 | 2 | 10 | 10 | 881.0 |
| 12 | 2 | mobius | es | — | — | 0 | 0 | 3557.1 |
| 12 | 2 | quadratic | poly | — | — | 0 | 0 | 1951.6 |
| 12 | 2 | quadratic | fixed | 2 | 2 | 10 | 10 | 854.3 |
| 12 | 2 | quadratic | lattice | 2 | 2 | 10 | 10 | 1729.0 |
| 12 | 2 | quadratic | es | — | — | 0 | 0 | 5603.8 |
| 12 | 2 | structured | poly | — | — | 3 | 3 | 1936.5 |
| 12 | 2 | structured | fixed | — | — | 9 | 3 | 822.0 |
| 12 | 2 | structured | lattice | — | — | 9 | 3 | 1883.9 |
| 12 | 2 | structured | es | — | — | 0 | 0 | 4803.5 |
| 12 | 2 | structured | corrected | 2 | 2 | 9 | 9 | 1763.3 |
| 12 | 2 | generic | poly | — | — | 0 | 0 | 1960.0 |
| 12 | 2 | generic | fixed | — | — | 0 | 0 | 1807.4 |
| 12 | 2 | generic | lattice | — | — | 0 | 0 | 28584.8 |
| 12 | 2 | generic | es | — | — | 0 | 0 | 9246.2 |
| 12 | 3 | mobius | poly | — | — | 0 | 0 | 1154.2 |
| 12 | 3 | mobius | fixed | 2 | 2 | 10 | 10 | 715.9 |
| 12 | 3 | mobius | lattice | 2 | 2 | 10 | 10 | 1567.7 |
| 12 | 3 | mobius | es | — | — | 0 | 0 | 3561.3 |
| 12 | 3 | quadratic | poly | — | — | 0 | 0 | 1954.8 |
| 12 | 3 | quadratic | fixed | 2 | 2 | 10 | 10 | 1039.7 |
| 12 | 3 | quadratic | lattice | 2 | 2 | 10 | 10 | 3713.7 |
| 12 | 3 | quadratic | es | — | — | 0 | 0 | 5668.2 |
| 12 | 3 | structured | poly | — | — | 2 | 2 | 1934.9 |
| 12 | 3 | structured | fixed | — | — | 10 | 2 | 1007.0 |
| 12 | 3 | structured | lattice | — | — | 10 | 2 | 3682.1 |
| 12 | 3 | structured | es | — | — | 0 | 0 | 4842.2 |
| 12 | 3 | structured | corrected | 2 | 2 | 10 | 10 | 3703.2 |
| 12 | 3 | generic | poly | — | — | 0 | 0 | 1944.7 |
| 12 | 3 | generic | fixed | — | — | 0 | 0 | 2809.3 |
| 12 | 3 | generic | lattice | — | — | 0 | 0 | 31981.0 |
| 12 | 3 | generic | es | — | — | 0 | 0 | 11051.0 |
| 12 | 4 | mobius | poly | — | — | 0 | 0 | 1146.1 |
| 12 | 4 | mobius | fixed | 2 | 2 | 10 | 10 | 780.8 |
| 12 | 4 | mobius | lattice | 2 | 2 | 10 | 10 | 2532.4 |
| 12 | 4 | mobius | es | — | — | 0 | 0 | 3606.8 |
| 12 | 4 | quadratic | poly | — | — | 0 | 0 | 1943.7 |
| 12 | 4 | quadratic | fixed | 4 | 4 | 10 | 10 | 1228.1 |
| 12 | 4 | quadratic | lattice | 4 | 4 | 10 | 10 | 6856.3 |
| 12 | 4 | quadratic | es | — | — | 0 | 0 | 5518.4 |
| 12 | 4 | structured | poly | — | — | 1 | 1 | 1940.0 |
| 12 | 4 | structured | fixed | — | — | 9 | 1 | 1162.8 |
| 12 | 4 | structured | lattice | — | — | 9 | 1 | 6936.7 |
| 12 | 4 | structured | es | — | — | 0 | 0 | 4833.8 |
| 12 | 4 | structured | corrected | 4 | 4 | 9 | 9 | 7605.1 |
| 12 | 4 | generic | poly | — | — | 0 | 0 | 1938.4 |
| 12 | 4 | generic | fixed | — | — | 0 | 0 | 3642.6 |
| 12 | 4 | generic | lattice | — | — | 0 | 0 | 26535.3 |
| 12 | 4 | generic | es | — | — | 0 | 0 | 9221.6 |
| 12 | 6 | mobius | poly | — | — | 0 | 0 | 1145.0 |
| 12 | 6 | mobius | fixed | 2 | 2 | 10 | 10 | 871.8 |
| 12 | 6 | mobius | lattice | 2 | 2 | 10 | 10 | 3827.9 |
| 12 | 6 | mobius | es | — | — | 0 | 0 | 3590.4 |
| 12 | 6 | quadratic | poly | — | — | 0 | 0 | 1950.0 |
| 12 | 6 | quadratic | fixed | 4 | 4 | 10 | 10 | 1496.0 |
| 12 | 6 | quadratic | lattice | 4 | 4 | 10 | 10 | 11682.5 |
| 12 | 6 | quadratic | es | — | — | 0 | 0 | 5859.2 |
| 12 | 6 | structured | poly | — | — | 0 | 0 | 1942.8 |
| 12 | 6 | structured | fixed | — | — | 9 | 0 | 1430.8 |
| 12 | 6 | structured | lattice | — | — | 9 | 0 | 11736.7 |
| 12 | 6 | structured | es | — | — | 0 | 0 | 4831.4 |
| 12 | 6 | structured | corrected | 4 | 4 | 9 | 9 | 10847.7 |
| 12 | 6 | generic | poly | — | — | 0 | 0 | 1971.1 |
| 12 | 6 | generic | fixed | — | — | 0 | 0 | 5513.8 |
| 12 | 6 | generic | lattice | — | — | 0 | 0 | 28427.4 |
| 12 | 6 | generic | es | — | — | 0 | 0 | 9015.3 |
| 12 | 12 | mobius | poly | — | — | 0 | 0 | 1156.6 |
| 12 | 12 | mobius | fixed | 4 | 4 | 10 | 10 | 1489.3 |
| 12 | 12 | mobius | lattice | 4 | 4 | 10 | 10 | 6188.9 |
| 12 | 12 | mobius | es | — | — | 0 | 0 | 3549.2 |
| 12 | 12 | quadratic | poly | — | — | 0 | 0 | 1936.2 |
| 12 | 12 | quadratic | fixed | 8 | 8 | 10 | 10 | 2928.5 |
| 12 | 12 | quadratic | lattice | 8 | 8 | 10 | 10 | 17579.2 |
| 12 | 12 | quadratic | es | — | — | 0 | 0 | 5523.8 |
| 12 | 12 | structured | poly | — | — | 0 | 0 | 1969.7 |
| 12 | 12 | structured | fixed | — | — | 9 | 0 | 4283.1 |
| 12 | 12 | structured | lattice | — | — | 9 | 0 | 20652.3 |
| 12 | 12 | structured | es | — | — | 0 | 0 | 5932.5 |
| 12 | 12 | structured | corrected | 8 | 8 | 9 | 9 | 21079.3 |
| 12 | 12 | generic | poly | — | — | 0 | 0 | 1977.4 |
| 12 | 12 | generic | fixed | — | — | 0 | 0 | 11560.9 |
| 12 | 12 | generic | lattice | — | — | 0 | 0 | 26911.2 |
| 12 | 12 | generic | es | — | — | 0 | 0 | 9059.4 |
| 16 | 1 | mobius | poly | — | — | 0 | 0 | 1628.5 |
| 16 | 1 | mobius | fixed | 2 | 2 | 10 | 10 | 237.1 |
| 16 | 1 | mobius | lattice | 2 | 2 | 10 | 10 | 204.9 |
| 16 | 1 | mobius | es | — | — | 0 | 0 | 2436.6 |
| 16 | 1 | quadratic | poly | — | — | 0 | 0 | 2787.7 |
| 16 | 1 | quadratic | fixed | 2 | 2 | 10 | 10 | 380.7 |
| 16 | 1 | quadratic | lattice | 2 | 2 | 10 | 10 | 349.0 |
| 16 | 1 | quadratic | es | — | — | 0 | 0 | 3129.9 |
| 16 | 1 | structured | poly | 2 | — | 6 | 6 | 102.3 |
| 16 | 1 | structured | fixed | 2 | — | 10 | 6 | 443.6 |
| 16 | 1 | structured | lattice | 2 | — | 10 | 6 | 423.9 |
| 16 | 1 | structured | es | — | — | 0 | 0 | 3091.7 |
| 16 | 1 | structured | corrected | 2 | 2 | 10 | 10 | 406.4 |
| 16 | 1 | generic | poly | — | — | 0 | 0 | 2784.7 |
| 16 | 1 | generic | fixed | — | — | 0 | 0 | 1160.2 |
| 16 | 1 | generic | lattice | — | — | 0 | 0 | 40371.3 |
| 16 | 1 | generic | es | — | — | 0 | 0 | 11149.5 |
| 16 | 2 | mobius | poly | — | — | 0 | 0 | 1623.3 |
| 16 | 2 | mobius | fixed | 2 | 2 | 10 | 10 | 319.9 |
| 16 | 2 | mobius | lattice | 2 | 2 | 10 | 10 | 657.8 |
| 16 | 2 | mobius | es | — | — | 0 | 0 | 2482.3 |
| 16 | 2 | quadratic | poly | — | — | 0 | 0 | 2791.7 |
| 16 | 2 | quadratic | fixed | 2 | 2 | 10 | 10 | 662.1 |
| 16 | 2 | quadratic | lattice | 2 | 2 | 10 | 10 | 1829.3 |
| 16 | 2 | quadratic | es | — | — | 0 | 0 | 4224.5 |
| 16 | 2 | structured | poly | 2 | — | 5 | 5 | 2764.6 |
| 16 | 2 | structured | fixed | 2 | — | 10 | 5 | 743.9 |
| 16 | 2 | structured | lattice | 2 | — | 10 | 5 | 1745.2 |
| 16 | 2 | structured | es | — | — | 0 | 0 | 3111.8 |
| 16 | 2 | structured | corrected | 2 | 2 | 10 | 10 | 1723.2 |
| 16 | 2 | generic | poly | — | — | 0 | 0 | 2797.0 |
| 16 | 2 | generic | fixed | — | — | 0 | 0 | 2484.1 |
| 16 | 2 | generic | lattice | — | — | 0 | 0 | 41690.7 |
| 16 | 2 | generic | es | — | — | 0 | 0 | 11154.4 |
| 16 | 4 | mobius | poly | — | — | 0 | 0 | 1623.7 |
| 16 | 4 | mobius | fixed | 2 | 2 | 10 | 10 | 655.2 |
| 16 | 4 | mobius | lattice | 2 | 2 | 10 | 10 | 1742.0 |
| 16 | 4 | mobius | es | — | — | 0 | 0 | 2434.1 |
| 16 | 4 | quadratic | poly | — | — | 0 | 0 | 2776.2 |
| 16 | 4 | quadratic | fixed | 2 | 2 | 10 | 10 | 1234.7 |
| 16 | 4 | quadratic | lattice | 2 | 2 | 10 | 10 | 4826.3 |
| 16 | 4 | quadratic | es | — | — | 0 | 0 | 3146.8 |
| 16 | 4 | structured | poly | — | — | 0 | 0 | 2792.2 |
| 16 | 4 | structured | fixed | — | — | 10 | 0 | 1174.0 |
| 16 | 4 | structured | lattice | — | — | 10 | 0 | 4782.1 |
| 16 | 4 | structured | es | — | — | 0 | 0 | 3098.7 |
| 16 | 4 | structured | corrected | 2 | 2 | 10 | 10 | 4775.2 |
| 16 | 4 | generic | poly | — | — | 0 | 0 | 2806.2 |
| 16 | 4 | generic | fixed | — | — | 0 | 0 | 4843.9 |
| 16 | 4 | generic | lattice | — | — | 0 | 0 | 40000.7 |
| 16 | 4 | generic | es | — | — | 0 | 0 | 12042.9 |
| 16 | 8 | mobius | poly | — | — | 0 | 0 | 1635.6 |
| 16 | 8 | mobius | fixed | 2 | 2 | 10 | 10 | 1216.0 |
| 16 | 8 | mobius | lattice | 2 | 2 | 10 | 10 | 3943.8 |
| 16 | 8 | mobius | es | — | — | 0 | 0 | 2463.1 |
| 16 | 8 | quadratic | poly | — | — | 0 | 0 | 2772.4 |
| 16 | 8 | quadratic | fixed | 4 | 4 | 10 | 10 | 2452.0 |
| 16 | 8 | quadratic | lattice | 4 | 4 | 10 | 10 | 10923.6 |
| 16 | 8 | quadratic | es | — | — | 0 | 0 | 3136.2 |
| 16 | 8 | structured | poly | — | — | 0 | 0 | 2782.5 |
| 16 | 8 | structured | fixed | — | — | 10 | 0 | 2326.3 |
| 16 | 8 | structured | lattice | — | — | 10 | 0 | 10936.1 |
| 16 | 8 | structured | es | — | — | 0 | 0 | 3070.0 |
| 16 | 8 | structured | corrected | 4 | 4 | 10 | 10 | 11021.8 |
| 16 | 8 | generic | poly | — | — | 0 | 0 | 2805.2 |
| 16 | 8 | generic | fixed | — | — | 0 | 0 | 10473.9 |
| 16 | 8 | generic | lattice | — | — | 0 | 0 | 48597.3 |
| 16 | 8 | generic | es | — | — | 0 | 0 | 13471.9 |
| 16 | 16 | mobius | poly | — | — | 0 | 0 | 1642.5 |
| 16 | 16 | mobius | fixed | 4 | 4 | 10 | 10 | 2583.9 |
| 16 | 16 | mobius | lattice | 4 | 4 | 10 | 10 | 8299.9 |
| 16 | 16 | mobius | es | — | — | 0 | 0 | 2465.5 |
| 16 | 16 | quadratic | poly | — | — | 0 | 0 | 2776.6 |
| 16 | 16 | quadratic | fixed | 8 | 8 | 10 | 10 | 4899.9 |
| 16 | 16 | quadratic | lattice | 8 | 8 | 10 | 10 | 23554.8 |
| 16 | 16 | quadratic | es | — | — | 0 | 0 | 3140.5 |
| 16 | 16 | structured | poly | — | — | 0 | 0 | 2752.8 |
| 16 | 16 | structured | fixed | — | — | 10 | 0 | 4565.4 |
| 16 | 16 | structured | lattice | — | — | 10 | 0 | 22559.7 |
| 16 | 16 | structured | es | — | — | 0 | 0 | 2982.1 |
| 16 | 16 | structured | corrected | 8 | 8 | 10 | 10 | 22598.2 |
| 16 | 16 | generic | poly | — | — | 0 | 0 | 2750.1 |
| 16 | 16 | generic | fixed | — | — | 0 | 0 | 20342.7 |
| 16 | 16 | generic | lattice | — | — | 0 | 0 | 38228.7 |
| 16 | 16 | generic | es | — | — | 0 | 0 | 10636.2 |
