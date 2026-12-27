# R14 • Implicit relation learning

Ten seeded targets per divisor of each degree, shared nested prefixes. Each threshold
pair gives the first measured m reaching 50% / 90% within a field and regime,
pooled over sampled degrees. A dash means never reached. Recall uses mean branch
recall. Abstentions score zero. Counts and mean learner times cover all prefixes.
The single-root row reuses SRM coefficients and inverse, with zero extra training time.
Its fit and forward scores reflect the truncated answers. Directed graphs have no
inverse model. Rank is the rank of the two-column relation system.

n | regime | method | trials | abstained | fit | exact | forward | inverse | exact m | forward m | recall m | mean μs
---|---|---|---|---|---|---|---|---|---|---|---|---
4 | uniform | relation_fixed | 150 | 32 | 118 | 118 | 118 | 118 | 2/2 | 2/2 | 2/2 | 0.62
4 | uniform | relation_srm | 150 | 9 | 141 | 136 | 136 | 136 | 1/2 | 1/2 | 1/2 | 3.52
4 | uniform | relation_srm_loose | 150 | 7 | 143 | 137 | 137 | 137 | 1/2 | 1/2 | 1/2 | 3.53
4 | uniform | directed_r1 | 150 | 103 | 47 | 0 | 0 | 0 | –/– | –/– | –/– | 6.72
4 | uniform | directed_r2 | 150 | 130 | 20 | 0 | 0 | 0 | –/– | –/– | –/– | 7.89
4 | uniform | directed_r4 | 150 | 144 | 6 | 0 | 0 | 0 | –/– | –/– | –/– | 10.67
4 | uniform | single_root | 150 | 9 | 18 | 136 | 0 | 136 | 1/2 | –/– | 2/– | 0.0
4 | single_first | relation_fixed | 120 | 30 | 90 | 90 | 90 | 90 | 2/2 | 2/2 | 2/2 | 0.55
4 | single_first | relation_srm | 120 | 14 | 106 | 101 | 101 | 101 | 2/2 | 2/2 | 2/2 | 3.14
4 | single_first | relation_srm_loose | 120 | 10 | 110 | 102 | 102 | 102 | 2/2 | 2/2 | 2/2 | 2.93
4 | single_first | directed_r1 | 120 | 73 | 47 | 0 | 0 | 0 | –/– | –/– | –/– | 6.14
4 | single_first | directed_r2 | 120 | 108 | 12 | 0 | 0 | 0 | –/– | –/– | –/– | 7.19
4 | single_first | directed_r4 | 120 | 87 | 33 | 0 | 0 | 0 | –/– | –/– | 8/– | 9.4
4 | single_first | single_root | 120 | 14 | 106 | 101 | 0 | 101 | 2/2 | –/– | 2/– | 0.0
4 | single_random | relation_fixed | 120 | 30 | 90 | 90 | 90 | 90 | 2/2 | 2/2 | 2/2 | 0.54
4 | single_random | relation_srm | 120 | 14 | 106 | 104 | 104 | 104 | 2/2 | 2/2 | 2/2 | 3.2
4 | single_random | relation_srm_loose | 120 | 9 | 111 | 105 | 105 | 105 | 1/2 | 1/2 | 1/2 | 3.07
4 | single_random | directed_r1 | 120 | 75 | 45 | 0 | 0 | 0 | –/– | –/– | –/– | 6.02
4 | single_random | directed_r2 | 120 | 101 | 19 | 0 | 0 | 0 | –/– | –/– | –/– | 7.08
4 | single_random | directed_r4 | 120 | 116 | 4 | 0 | 0 | 0 | –/– | –/– | –/– | 9.25
4 | single_random | single_root | 120 | 14 | 17 | 104 | 0 | 104 | 2/2 | –/– | 2/– | 0.0
6 | uniform | relation_fixed | 240 | 40 | 200 | 200 | 200 | 200 | 2/2 | 2/2 | 2/2 | 1.64
6 | uniform | relation_srm | 240 | 6 | 234 | 227 | 227 | 227 | 1/2 | 1/2 | 1/2 | 7.13
6 | uniform | relation_srm_loose | 240 | 3 | 237 | 227 | 227 | 227 | 1/2 | 1/2 | 1/2 | 6.81
6 | uniform | directed_r1 | 240 | 163 | 77 | 0 | 0 | 0 | –/– | –/– | –/– | 14.73
6 | uniform | directed_r2 | 240 | 191 | 49 | 0 | 0 | 0 | –/– | –/– | –/– | 17.49
6 | uniform | directed_r4 | 240 | 211 | 29 | 0 | 0 | 0 | –/– | –/– | –/– | 25.95
6 | uniform | single_root | 240 | 6 | 28 | 227 | 0 | 227 | 1/2 | –/– | 2/– | 0.0
6 | single_first | relation_fixed | 240 | 40 | 200 | 200 | 200 | 200 | 2/2 | 2/2 | 2/2 | 1.73
6 | single_first | relation_srm | 240 | 5 | 235 | 228 | 228 | 228 | 1/2 | 1/2 | 1/2 | 7.13
6 | single_first | relation_srm_loose | 240 | 3 | 237 | 228 | 228 | 228 | 1/2 | 1/2 | 1/2 | 6.79
6 | single_first | directed_r1 | 240 | 168 | 72 | 0 | 0 | 0 | –/– | –/– | –/– | 14.75
6 | single_first | directed_r2 | 240 | 188 | 52 | 0 | 0 | 0 | –/– | –/– | –/– | 17.66
6 | single_first | directed_r4 | 240 | 207 | 33 | 0 | 0 | 0 | –/– | –/– | –/– | 26.31
6 | single_first | single_root | 240 | 5 | 235 | 228 | 0 | 228 | 1/2 | –/– | 2/– | 0.0
6 | single_random | relation_fixed | 240 | 40 | 200 | 200 | 200 | 200 | 2/2 | 2/2 | 2/2 | 1.76
6 | single_random | relation_srm | 240 | 6 | 234 | 226 | 226 | 226 | 1/2 | 1/2 | 1/2 | 7.12
6 | single_random | relation_srm_loose | 240 | 4 | 236 | 226 | 226 | 226 | 1/2 | 1/2 | 1/2 | 6.79
6 | single_random | directed_r1 | 240 | 166 | 74 | 0 | 0 | 0 | –/– | –/– | –/– | 14.65
6 | single_random | directed_r2 | 240 | 197 | 43 | 0 | 0 | 0 | –/– | –/– | –/– | 17.75
6 | single_random | directed_r4 | 240 | 218 | 22 | 0 | 0 | 0 | –/– | –/– | –/– | 26.64
6 | single_random | single_root | 240 | 6 | 32 | 226 | 0 | 226 | 1/2 | –/– | 2/– | 0.0
8 | uniform | relation_fixed | 240 | 40 | 200 | 200 | 200 | 200 | 2/2 | 2/2 | 2/2 | 0.81
8 | uniform | relation_srm | 240 | 2 | 238 | 228 | 228 | 228 | 1/2 | 1/2 | 1/2 | 8.84
8 | uniform | relation_srm_loose | 240 | 2 | 238 | 228 | 228 | 228 | 1/2 | 1/2 | 1/2 | 8.14
8 | uniform | directed_r1 | 240 | 164 | 76 | 0 | 0 | 0 | –/– | –/– | –/– | 19.29
8 | uniform | directed_r2 | 240 | 230 | 10 | 0 | 0 | 0 | –/– | –/– | –/– | 25.43
8 | uniform | directed_r4 | 240 | 235 | 5 | 0 | 0 | 0 | –/– | –/– | –/– | 39.69
8 | uniform | single_root | 240 | 2 | 26 | 228 | 0 | 228 | 1/2 | –/– | 2/– | 0.0
8 | single_first | relation_fixed | 240 | 40 | 200 | 200 | 200 | 200 | 2/2 | 2/2 | 2/2 | 0.8
8 | single_first | relation_srm | 240 | 3 | 237 | 228 | 228 | 228 | 1/2 | 1/2 | 1/2 | 8.83
8 | single_first | relation_srm_loose | 240 | 3 | 237 | 228 | 228 | 228 | 1/2 | 1/2 | 1/2 | 8.2
8 | single_first | directed_r1 | 240 | 165 | 75 | 0 | 0 | 0 | –/– | –/– | –/– | 19.25
8 | single_first | directed_r2 | 240 | 233 | 7 | 0 | 0 | 0 | –/– | –/– | –/– | 25.46
8 | single_first | directed_r4 | 240 | 238 | 2 | 0 | 0 | 0 | –/– | –/– | –/– | 40.04
8 | single_first | single_root | 240 | 3 | 237 | 228 | 0 | 228 | 1/2 | –/– | 2/– | 0.0
8 | single_random | relation_fixed | 240 | 40 | 200 | 200 | 200 | 200 | 2/2 | 2/2 | 2/2 | 0.81
8 | single_random | relation_srm | 240 | 2 | 238 | 229 | 229 | 229 | 1/2 | 1/2 | 1/2 | 8.91
8 | single_random | relation_srm_loose | 240 | 1 | 239 | 229 | 229 | 229 | 1/2 | 1/2 | 1/2 | 8.21
8 | single_random | directed_r1 | 240 | 162 | 78 | 0 | 0 | 0 | –/– | –/– | –/– | 19.4
8 | single_random | directed_r2 | 240 | 228 | 12 | 0 | 0 | 0 | –/– | –/– | –/– | 25.53
8 | single_random | directed_r4 | 240 | 235 | 5 | 0 | 0 | 0 | –/– | –/– | –/– | 40.13
8 | single_random | single_root | 240 | 2 | 35 | 229 | 0 | 229 | 1/2 | –/– | 2/– | 0.0

## Two observations

- uniform relation_fixed recovered 108/110 relations, 108/108 at full rank. Returned degree matched the minimal degree in 28/110.
- uniform relation_srm recovered 110/110 relations, 108/108 at full rank. Returned degree matched the minimal degree in 110/110.
- uniform relation_srm_loose recovered 110/110 relations, 108/108 at full rank. Returned degree matched the minimal degree in 110/110.
- single_first relation_fixed recovered 110/110 relations, 110/110 at full rank. Returned degree matched the minimal degree in 28/110.
- single_first relation_srm recovered 110/110 relations, 110/110 at full rank. Returned degree matched the minimal degree in 110/110.
- single_first relation_srm_loose recovered 110/110 relations, 110/110 at full rank. Returned degree matched the minimal degree in 110/110.
- single_random relation_fixed recovered 110/110 relations, 110/110 at full rank. Returned degree matched the minimal degree in 28/110.
- single_random relation_srm recovered 110/110 relations, 110/110 at full rank. Returned degree matched the minimal degree in 110/110.
- single_random relation_srm_loose recovered 110/110 relations, 110/110 at full rank. Returned degree matched the minimal degree in 110/110.

## Monte Carlo diagnostics

- Largest per-input first-root share deviation from half among exact models was 0.3077 over 26 draws at that input.
- Exact model = true. Full coverage 110/110. Mean support recall 1.0000, precision 1.0000, empirical TV 0.0611. First root among on-target draws 225752/450560.
- Exact model = false. Full coverage 0/76. Mean support recall 0.0445, precision 0.0445, empirical TV 0.9574. First root among on-target draws 6927/13678.

Each distinct valid learned relation per target gets 4096 draws using target seed
plus 500000. Join sample to id in r14_samples.csv (0 means no sampler).
Frequency counts follow the target's supported inputs in field enumeration order,
two roots each in enumeration order. The remaining draws are off target.
These measurements concern only the normalized noiseless model.
