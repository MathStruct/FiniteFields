# R17 · Five baselines on the R16 pilot

Use the [R16 environment and splits](r16_protocol.md), parent d3b7e7f.
From research/finite_learning run

```sh
export OPENBLAS_NUM_THREADS=1
julia --project=. test_r4.jl
julia --project=. test_r16.jl
julia --project=. test_r17.jl
julia --project=. bench_r17.jl
julia --project=. r17_experiment.jl > results/r17_raw.csv
```

Each method gets one fixed configuration, no tuning, no validation access
and a fresh Xoshiro(17) for learner randomness, independent of generator
streams. Thus the ten trials vary the data and circuit starts while sharing
the same random proposal stream within a shape. The ten seeds therefore
do not measure variability across independent learner random streams.
Warm up on seed 0.
Stop on zero training errors, 256 training passes or 10 seconds, whichever
comes first. Time includes preparation. Check between scores and after
update epochs, discarding incomplete rounds. Count every example evaluated,
including initialization, with a cached incumbent. Score the first best
checkpoint once on test using exact whole elements.

## Circuit learners

All three start at R16's initial tuple and accept strict improvements only.

- Random draws a fresh full tuple uniformly with replacement each round.
- Coordinate scores every nonzero additive offset in R15 order from the
  same base, then takes the first minimum. Stop at a local minimum or
  when a complete sweep no longer fits. Return immediately
  on the first zero because no later candidate can improve on it.
- Formal samples one training row with replacement (one example charged).
  Evaluate the original circuit over pairs of value and parameter partials,
  with coordinate unit vectors for parameters and zero vectors for inputs.
  Add componentwise and use the product rule. Propose all coordinates at
  once by adding (target minus value) times the partial vector. Charge a
  full training score even for zero moves. This is a proposal heuristic.
  The tests compare against termwise differentiation of the expanded
  circuits and compare x to a product of q copies of x at every field value.
  In particular the shared bias square contributes zero derivative.

## Bit learners

Reuse R4's least-significant-bit first nimber encoding for each of the
four inputs and the single target. Reassemble predictions with from_bits.
These models have different parameter spaces and their own starts. R11's
activated affine parameter space also differs and is excluded.

- RDA uses [Wilson and Zanasi, Definitions 23–24](https://arxiv.org/pdf/2101.10488)
  via R4's rda_step! on affine bit features (constant and individual bits).
  Initialize zero weights. For each wrong output bit XOR the active features
  into its weight column. This keeps the model linear in parameters even
  on extension-field data. Affine bit features can represent field-linear
  targets but cannot capture arbitrary products of input bits. [Golbert, §2](https://arxiv.org/pdf/2505.03791)
  uses a dedicated composite gate, which would change the architecture.
- MLP reuses R4's Float32 Adam and binary cross-entropy on ±1 inputs,
  Gaussian weights and zero biases, with two ReLU layers reduced from
  256 to 8 units and batches increased from 64 to 512 to limit pilot cost.
  Use learning rate 0.001 and predict one for positive logits.

Both shuffle each epoch and pay one pass for updates and one for scoring,
up to 127 epochs after initialization. Snapshot the first minimum including
epoch zero, changing R4's final-epoch MLP selection for this comparison.

With batch size 512, GF(2) and GF(4) each get one Adam step per epoch
(at most 127 steps total). GF(16) gets 64 steps per epoch. This limits
what the smaller-field results tell us about the MLP under longer training.

## Local measurements

At 65 passes maximum on GF(16) rejoin seed 1, one warmed run measured
random 9.0 ms, coordinate 8.1 ms, formal 9.7 ms, RDA 294 ms and MLP
218 ms. Allocations were 2.1 KiB, 1.1 KiB, 1.1 KiB, 43.6 MiB and
684 MiB respectively (cumulative). The formal profile sampled errors
in 126 of 126 fit samples. Timings depend on load and garbage collection.

Review identified redundant scoring after coordinate descent found zero.
Rerunning all 240 coordinate fits with immediate stopping saved 2,593,240
example evaluations across 18 fits. All training errors and held-out accuracies
were unchanged. The other four methods retain their original measurements.
Formal still scores unchanged proposals under its fixed policy. This may
waste passes when many sampled examples are already correct.

## Held-out results

Means over ten seeds per cell. Each entry gives exact test accuracy, training passes (examples divided by training size) and fit milliseconds. See [per-fit data](results/r17_raw.csv).

### GF(2)

| Circuit | Labels | Random | Coordinate | Formal | RDA | MLP |
|---|---|---:|---:|---:|---:|---:|
| tree | teacher | 0.9250 / 8.0 / 0.001 | 0.8500 / 4.4 / 0.001 | 0.6500 / 204.5 / 0.017 | 0.4000 / 204.4 / 0.041 | 0.6250 / 213.6 / 0.673 |
| tree | control | 0.4250 / 256.0 / 0.020 | 0.4250 / 6.7 / 0.001 | 0.4000 / 255.2 / 0.021 | 0.5500 / 198.4 / 0.040 | 0.4000 / 243.0 / 0.762 |
| shared | teacher | 1.0000 / 4.2 / 0.001 | 0.8500 / 2.2 / 0.001 | 1.0000 / 2.8 / 0.001 | 0.7000 / 229.8 / 0.046 | 0.6250 / 221.6 / 0.697 |
| shared | control | 0.4000 / 256.0 / 0.019 | 0.3750 / 4.4 / 0.001 | 0.4000 / 255.2 / 0.019 | 0.5500 / 198.4 / 0.040 | 0.4000 / 243.0 / 1.379 |
| rejoin | teacher | 0.9000 / 17.1 / 0.002 | 0.5500 / 6.6 / 0.001 | 0.5250 / 205.1 / 0.022 | 0.5500 / 117.4 / 0.025 | 0.6250 / 147.8 / 0.468 |
| rejoin | control | 0.4500 / 256.0 / 0.021 | 0.5250 / 7.4 / 0.001 | 0.5500 / 255.2 / 0.026 | 0.5500 / 198.4 / 0.039 | 0.4000 / 243.0 / 0.764 |
| linear | teacher | 1.0000 / 27.6 / 0.003 | 0.6000 / 6.0 / 0.001 | 0.4000 / 231.2 / 0.021 | 1.0000 / 29.8 / 0.009 | 0.5500 / 228.2 / 0.717 |
| linear | control | 0.5500 / 206.7 / 0.016 | 0.3750 / 8.7 / 0.001 | 0.3750 / 255.2 / 0.023 | 0.5500 / 198.4 / 0.040 | 0.4000 / 243.0 / 0.770 |

### GF(4)

| Circuit | Labels | Random | Coordinate | Formal | RDA | MLP |
|---|---|---:|---:|---:|---:|---:|
| tree | teacher | 1.0000 / 45.1 / 0.027 | 0.7656 / 12.4 / 0.007 | 0.5469 / 208.1 / 0.123 | 0.2875 / 255.0 / 0.649 | 0.3656 / 255.0 / 2.750 |
| tree | control | 0.2672 / 256.0 / 0.149 | 0.2391 / 17.2 / 0.010 | 0.2703 / 256.0 / 0.151 | 0.2391 / 255.0 / 0.661 | 0.2578 / 255.0 / 3.138 |
| shared | teacher | 1.0000 / 15.8 / 0.009 | 0.6547 / 7.1 / 0.004 | 0.6531 / 131.2 / 0.073 | 0.2922 / 255.0 / 0.650 | 0.3016 / 255.0 / 2.803 |
| shared | control | 0.2562 / 256.0 / 0.145 | 0.2422 / 11.8 / 0.007 | 0.2719 / 256.0 / 0.144 | 0.2391 / 255.0 / 0.678 | 0.2578 / 255.0 / 2.679 |
| rejoin | teacher | 0.5953 / 202.5 / 0.125 | 0.5016 / 27.8 / 0.017 | 0.4750 / 230.9 / 0.149 | 0.2578 / 255.0 / 0.655 | 0.3766 / 255.0 / 2.988 |
| rejoin | control | 0.2125 / 256.0 / 0.158 | 0.2188 / 27.4 / 0.017 | 0.2422 / 256.0 / 0.166 | 0.2391 / 255.0 / 0.659 | 0.2578 / 255.0 / 2.503 |
| linear | teacher | 0.4188 / 202.5 / 0.115 | 0.2906 / 22.5 / 0.013 | 0.4359 / 201.5 / 0.116 | 1.0000 / 18.4 / 0.047 | 0.2156 / 255.0 / 2.482 |
| linear | control | 0.2641 / 256.0 / 0.141 | 0.2547 / 31.0 / 0.017 | 0.2391 / 256.0 / 0.148 | 0.2391 / 255.0 / 0.641 | 0.2578 / 255.0 / 2.470 |

### GF(16)

| Circuit | Labels | Random | Coordinate | Formal | RDA | MLP |
|---|---|---:|---:|---:|---:|---:|
| tree | teacher | 0.2967 / 218.3 / 28.227 | 0.0830 / 86.5 / 11.230 | 0.0987 / 255.0 / 32.105 | 0.0617 / 255.0 / 1036.884 | 0.1311 / 255.0 / 771.154 |
| tree | control | 0.0614 / 256.0 / 32.823 | 0.0625 / 113.5 / 14.835 | 0.0630 / 255.0 / 31.658 | 0.0614 / 255.0 / 1029.646 | 0.0626 / 255.0 / 773.840 |
| shared | teacher | 0.5327 / 201.0 / 24.969 | 0.3467 / 44.1 / 5.355 | 0.1593 / 232.8 / 28.700 | 0.0668 / 255.0 / 1032.457 | 0.1222 / 255.0 / 770.900 |
| shared | control | 0.0620 / 256.0 / 31.689 | 0.0612 / 79.0 / 9.575 | 0.0620 / 255.0 / 31.189 | 0.0614 / 255.0 / 1032.235 | 0.0626 / 255.0 / 766.395 |
| rejoin | teacher | 0.0980 / 256.0 / 34.857 | 0.0742 / 133.0 / 17.931 | 0.1014 / 255.0 / 34.563 | 0.0629 / 255.0 / 1052.495 | 0.1501 / 255.0 / 758.809 |
| rejoin | control | 0.0622 / 256.0 / 34.715 | 0.0623 / 133.0 / 17.940 | 0.0627 / 255.0 / 34.260 | 0.0614 / 255.0 / 1047.776 | 0.0626 / 255.0 / 767.394 |
| linear | teacher | 0.0597 / 256.0 / 32.548 | 0.0603 / 151.0 / 18.832 | 0.0594 / 255.0 / 32.102 | 1.0000 / 20.2 / 71.731 | 0.1313 / 255.0 / 763.569 |
| linear | control | 0.0638 / 256.0 / 32.568 | 0.0615 / 145.0 / 18.077 | 0.0622 / 255.0 / 31.950 | 0.0614 / 255.0 / 1055.770 | 0.0626 / 255.0 / 767.873 |
