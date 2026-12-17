# R11 summary (24 samples per run, λ = 16, per-bit mutation rate 1/(n(n+1)), neutral acceptance; 164 s)

Success = zero mismatches on the training samples within the evaluation budget; *generalised* = of the successes, how many also match the target on all of F; *final error* = mean fraction of mismatched training samples of the best layer found (over all trials); *median evals* and *median gens* are over the successful runs. The regularised fitness is Hamming loss + α · Σ_i w_H(φ_d(Ax_i + b)) (R7).

| field | n | d | activation | target | learner | trials | solved | median evals | median gens | final error | generalised |
|---|---|---|---|---|---|---|---|---|---|---|---|
| GF16 | 4 | 2 | inversion | generic | ES, mismatch loss | 16 | 8 | 37968 | 2373 | 0.16 | 8 |
| GF16 | 4 | 2 | inversion | generic | ES, Hamming loss | 16 | 5 | 1584 | 99 | 0.29 | 5 |
| GF16 | 4 | 2 | inversion | generic | ES, Hamming + 0.1 · syndrome | 16 | 6 | 41752 | 2610 | 0.33 | 6 |
| GF16 | 4 | 2 | inversion | generic | ES, Hamming + 1.0 · syndrome | 16 | 4 | 146240 | 9140 | 0.52 | 4 |
| GF16 | 4 | 2 | inversion | generic | ES, degree fitness (data-free) | 16 | 0 | - | - | 0.91 | 0 |
| GF16 | 4 | 2 | inversion | generic | random search, Hamming loss | 16 | 7 | 112977 | - | 0.18 | 7 |
| GF16 | 4 | 2 | inversion | structured | ES, mismatch loss | 16 | 10 | 30984 | 1936 | 0.15 | 10 |
| GF16 | 4 | 2 | inversion | structured | ES, Hamming loss | 16 | 4 | 90296 | 5644 | 0.28 | 4 |
| GF16 | 4 | 2 | inversion | structured | ES, Hamming + 0.1 · syndrome | 16 | 5 | 3568 | 223 | 0.27 | 5 |
| GF16 | 4 | 2 | inversion | structured | ES, Hamming + 1.0 · syndrome | 16 | 5 | 22624 | 1414 | 0.41 | 5 |
| GF16 | 4 | 2 | inversion | structured | ES, degree fitness (data-free) | 16 | 0 | - | - | 0.94 | 0 |
| GF16 | 4 | 2 | inversion | structured | random search, Hamming loss | 16 | 5 | 140092 | - | 0.22 | 5 |
| GF16 | 4 | 2 | gate | generic | ES, mismatch loss | 16 | 15 | 4496 | 281 | 0.02 | 15 |
| GF16 | 4 | 2 | gate | generic | ES, Hamming loss | 16 | 14 | 3520 | 220 | 0.04 | 14 |
| GF16 | 4 | 2 | gate | generic | ES, Hamming + 0.1 · syndrome | 16 | 14 | 12248 | 766 | 0.03 | 13 |
| GF16 | 4 | 2 | gate | generic | ES, Hamming + 1.0 · syndrome | 16 | 1 | 320 | 20 | 0.24 | 1 |
| GF16 | 4 | 2 | gate | generic | ES, degree fitness (data-free) | 16 | 0 | - | - | 0.87 | 0 |
| GF16 | 4 | 2 | gate | generic | random search, Hamming loss | 16 | 16 | 20913 | - | 0.00 | 16 |
| GF16 | 4 | 2 | gate | structured | ES, mismatch loss | 16 | 15 | 6288 | 393 | 0.02 | 14 |
| GF16 | 4 | 2 | gate | structured | ES, Hamming loss | 16 | 14 | 8072 | 504 | 0.02 | 14 |
| GF16 | 4 | 2 | gate | structured | ES, Hamming + 0.1 · syndrome | 16 | 15 | 8736 | 546 | 0.01 | 15 |
| GF16 | 4 | 2 | gate | structured | ES, Hamming + 1.0 · syndrome | 16 | 0 | - | - | 0.26 | 0 |
| GF16 | 4 | 2 | gate | structured | ES, degree fitness (data-free) | 16 | 0 | - | - | 0.85 | 0 |
| GF16 | 4 | 2 | gate | structured | random search, Hamming loss | 16 | 16 | 30213 | - | 0.00 | 16 |
| Nim{6, UInt8} | 6 | 2 | inversion | generic | ES, mismatch loss | 16 | 0 | - | - | 0.51 | 0 |
| Nim{6, UInt8} | 6 | 2 | inversion | generic | ES, Hamming loss | 16 | 0 | - | - | 0.76 | 0 |
| Nim{6, UInt8} | 6 | 2 | inversion | generic | ES, Hamming + 0.1 · syndrome | 16 | 0 | - | - | 0.87 | 0 |
| Nim{6, UInt8} | 6 | 2 | inversion | generic | ES, Hamming + 1.0 · syndrome | 16 | 0 | - | - | 0.85 | 0 |
| Nim{6, UInt8} | 6 | 2 | inversion | generic | ES, degree fitness (data-free) | 16 | 0 | - | - | 0.98 | 0 |
| Nim{6, UInt8} | 6 | 2 | inversion | generic | random search, Hamming loss | 16 | 0 | - | - | 0.77 | 0 |
| Nim{6, UInt8} | 6 | 2 | inversion | structured | ES, mismatch loss | 16 | 1 | 119632 | 7477 | 0.43 | 1 |
| Nim{6, UInt8} | 6 | 2 | inversion | structured | ES, Hamming loss | 16 | 0 | - | - | 0.83 | 0 |
| Nim{6, UInt8} | 6 | 2 | inversion | structured | ES, Hamming + 0.1 · syndrome | 16 | 0 | - | - | 0.81 | 0 |
| Nim{6, UInt8} | 6 | 2 | inversion | structured | ES, Hamming + 1.0 · syndrome | 16 | 0 | - | - | 0.88 | 0 |
| Nim{6, UInt8} | 6 | 2 | inversion | structured | ES, degree fitness (data-free) | 16 | 0 | - | - | 0.99 | 0 |
| Nim{6, UInt8} | 6 | 2 | inversion | structured | random search, Hamming loss | 16 | 0 | - | - | 0.83 | 0 |
| Nim{6, UInt8} | 6 | 2 | gate | generic | ES, mismatch loss | 16 | 1 | 119232 | 7452 | 0.33 | 1 |
| Nim{6, UInt8} | 6 | 2 | gate | generic | ES, Hamming loss | 16 | 2 | 107040 | 6690 | 0.31 | 2 |
| Nim{6, UInt8} | 6 | 2 | gate | generic | ES, Hamming + 0.1 · syndrome | 16 | 0 | - | - | 0.37 | 0 |
| Nim{6, UInt8} | 6 | 2 | gate | generic | ES, Hamming + 1.0 · syndrome | 16 | 0 | - | - | 0.55 | 0 |
| Nim{6, UInt8} | 6 | 2 | gate | generic | ES, degree fitness (data-free) | 16 | 0 | - | - | 0.86 | 0 |
| Nim{6, UInt8} | 6 | 2 | gate | generic | random search, Hamming loss | 16 | 0 | - | - | 0.57 | 0 |
| Nim{6, UInt8} | 6 | 2 | gate | structured | ES, mismatch loss | 16 | 1 | 102000 | 6375 | 0.34 | 1 |
| Nim{6, UInt8} | 6 | 2 | gate | structured | ES, Hamming loss | 16 | 3 | 40128 | 2508 | 0.29 | 3 |
| Nim{6, UInt8} | 6 | 2 | gate | structured | ES, Hamming + 0.1 · syndrome | 16 | 1 | 102528 | 6408 | 0.33 | 1 |
| Nim{6, UInt8} | 6 | 2 | gate | structured | ES, Hamming + 1.0 · syndrome | 16 | 0 | - | - | 0.54 | 0 |
| Nim{6, UInt8} | 6 | 2 | gate | structured | ES, degree fitness (data-free) | 16 | 0 | - | - | 0.85 | 0 |
| Nim{6, UInt8} | 6 | 2 | gate | structured | random search, Hamming loss | 16 | 0 | - | - | 0.57 | 0 |
| Nim{6, UInt8} | 6 | 3 | inversion | generic | ES, mismatch loss | 16 | 1 | 79472 | 4967 | 0.41 | 1 |
| Nim{6, UInt8} | 6 | 3 | inversion | generic | ES, Hamming loss | 16 | 0 | - | - | 0.86 | 0 |
| Nim{6, UInt8} | 6 | 3 | inversion | generic | ES, Hamming + 0.1 · syndrome | 16 | 0 | - | - | 0.84 | 0 |
| Nim{6, UInt8} | 6 | 3 | inversion | generic | ES, Hamming + 1.0 · syndrome | 16 | 0 | - | - | 0.95 | 0 |
| Nim{6, UInt8} | 6 | 3 | inversion | generic | ES, degree fitness (data-free) | 16 | 0 | - | - | 0.99 | 0 |
| Nim{6, UInt8} | 6 | 3 | inversion | generic | random search, Hamming loss | 16 | 0 | - | - | 0.83 | 0 |
| Nim{6, UInt8} | 6 | 3 | inversion | structured | ES, mismatch loss | 16 | 0 | - | - | 0.49 | 0 |
| Nim{6, UInt8} | 6 | 3 | inversion | structured | ES, Hamming loss | 16 | 0 | - | - | 0.85 | 0 |
| Nim{6, UInt8} | 6 | 3 | inversion | structured | ES, Hamming + 0.1 · syndrome | 16 | 0 | - | - | 0.85 | 0 |
| Nim{6, UInt8} | 6 | 3 | inversion | structured | ES, Hamming + 1.0 · syndrome | 16 | 0 | - | - | 0.90 | 0 |
| Nim{6, UInt8} | 6 | 3 | inversion | structured | ES, degree fitness (data-free) | 16 | 0 | - | - | 0.98 | 0 |
| Nim{6, UInt8} | 6 | 3 | inversion | structured | random search, Hamming loss | 16 | 0 | - | - | 0.79 | 0 |
| Nim{6, UInt8} | 6 | 3 | gate | generic | ES, mismatch loss | 16 | 0 | - | - | 0.43 | 0 |
| Nim{6, UInt8} | 6 | 3 | gate | generic | ES, Hamming loss | 16 | 1 | 6608 | 413 | 0.38 | 1 |
| Nim{6, UInt8} | 6 | 3 | gate | generic | ES, Hamming + 0.1 · syndrome | 16 | 0 | - | - | 0.42 | 0 |
| Nim{6, UInt8} | 6 | 3 | gate | generic | ES, Hamming + 1.0 · syndrome | 16 | 0 | - | - | 0.68 | 0 |
| Nim{6, UInt8} | 6 | 3 | gate | generic | ES, degree fitness (data-free) | 16 | 0 | - | - | 0.89 | 0 |
| Nim{6, UInt8} | 6 | 3 | gate | generic | random search, Hamming loss | 16 | 0 | - | - | 0.63 | 0 |
| Nim{6, UInt8} | 6 | 3 | gate | structured | ES, mismatch loss | 16 | 0 | - | - | 0.37 | 0 |
| Nim{6, UInt8} | 6 | 3 | gate | structured | ES, Hamming loss | 16 | 0 | - | - | 0.37 | 0 |
| Nim{6, UInt8} | 6 | 3 | gate | structured | ES, Hamming + 0.1 · syndrome | 16 | 1 | 180256 | 11266 | 0.40 | 1 |
| Nim{6, UInt8} | 6 | 3 | gate | structured | ES, Hamming + 1.0 · syndrome | 16 | 0 | - | - | 0.67 | 0 |
| Nim{6, UInt8} | 6 | 3 | gate | structured | ES, degree fitness (data-free) | 16 | 0 | - | - | 0.90 | 0 |
| Nim{6, UInt8} | 6 | 3 | gate | structured | random search, Hamming loss | 16 | 0 | - | - | 0.67 | 0 |
| GF256 | 8 | 4 | inversion | generic | ES, mismatch loss | 12 | 0 | - | - | 0.64 | 0 |
| GF256 | 8 | 4 | inversion | generic | ES, Hamming loss | 12 | 0 | - | - | 0.99 | 0 |
| GF256 | 8 | 4 | inversion | generic | ES, Hamming + 0.1 · syndrome | 12 | 0 | - | - | 0.96 | 0 |
| GF256 | 8 | 4 | inversion | generic | ES, Hamming + 1.0 · syndrome | 12 | 0 | - | - | 0.96 | 0 |
| GF256 | 8 | 4 | inversion | generic | ES, degree fitness (data-free) | 12 | 0 | - | - | 0.99 | 0 |
| GF256 | 8 | 4 | inversion | generic | random search, Hamming loss | 12 | 0 | - | - | 0.96 | 0 |
| GF256 | 8 | 4 | inversion | structured | ES, mismatch loss | 12 | 0 | - | - | 0.68 | 0 |
| GF256 | 8 | 4 | inversion | structured | ES, Hamming loss | 12 | 0 | - | - | 0.95 | 0 |
| GF256 | 8 | 4 | inversion | structured | ES, Hamming + 0.1 · syndrome | 12 | 0 | - | - | 0.97 | 0 |
| GF256 | 8 | 4 | inversion | structured | ES, Hamming + 1.0 · syndrome | 12 | 0 | - | - | 0.95 | 0 |
| GF256 | 8 | 4 | inversion | structured | ES, degree fitness (data-free) | 12 | 0 | - | - | 0.99 | 0 |
| GF256 | 8 | 4 | inversion | structured | random search, Hamming loss | 12 | 0 | - | - | 0.94 | 0 |
| GF256 | 8 | 4 | gate | generic | ES, mismatch loss | 12 | 0 | - | - | 0.56 | 0 |
| GF256 | 8 | 4 | gate | generic | ES, Hamming loss | 12 | 0 | - | - | 0.66 | 0 |
| GF256 | 8 | 4 | gate | generic | ES, Hamming + 0.1 · syndrome | 12 | 0 | - | - | 0.70 | 0 |
| GF256 | 8 | 4 | gate | generic | ES, Hamming + 1.0 · syndrome | 12 | 0 | - | - | 0.75 | 0 |
| GF256 | 8 | 4 | gate | generic | ES, degree fitness (data-free) | 12 | 0 | - | - | 0.97 | 0 |
| GF256 | 8 | 4 | gate | generic | random search, Hamming loss | 12 | 0 | - | - | 0.88 | 0 |
| GF256 | 8 | 4 | gate | structured | ES, mismatch loss | 12 | 0 | - | - | 0.56 | 0 |
| GF256 | 8 | 4 | gate | structured | ES, Hamming loss | 12 | 0 | - | - | 0.60 | 0 |
| GF256 | 8 | 4 | gate | structured | ES, Hamming + 0.1 · syndrome | 12 | 0 | - | - | 0.64 | 0 |
| GF256 | 8 | 4 | gate | structured | ES, Hamming + 1.0 · syndrome | 12 | 0 | - | - | 0.80 | 0 |
| GF256 | 8 | 4 | gate | structured | ES, degree fitness (data-free) | 12 | 0 | - | - | 0.95 | 0 |
| GF256 | 8 | 4 | gate | structured | random search, Hamming loss | 12 | 0 | - | - | 0.90 | 0 |
| Nim{12, UInt16} | 12 | 6 | inversion | generic | ES, mismatch loss | 8 | 0 | - | - | 0.80 | 0 |
| Nim{12, UInt16} | 12 | 6 | inversion | generic | ES, Hamming loss | 8 | 0 | - | - | 1.00 | 0 |
| Nim{12, UInt16} | 12 | 6 | inversion | generic | ES, Hamming + 0.1 · syndrome | 8 | 0 | - | - | 1.00 | 0 |
| Nim{12, UInt16} | 12 | 6 | inversion | generic | ES, Hamming + 1.0 · syndrome | 8 | 0 | - | - | 1.00 | 0 |
| Nim{12, UInt16} | 12 | 6 | inversion | generic | ES, degree fitness (data-free) | 8 | 0 | - | - | 1.00 | 0 |
| Nim{12, UInt16} | 12 | 6 | inversion | generic | random search, Hamming loss | 8 | 0 | - | - | 0.99 | 0 |
| Nim{12, UInt16} | 12 | 6 | inversion | structured | ES, mismatch loss | 8 | 0 | - | - | 0.82 | 0 |
| Nim{12, UInt16} | 12 | 6 | inversion | structured | ES, Hamming loss | 8 | 0 | - | - | 1.00 | 0 |
| Nim{12, UInt16} | 12 | 6 | inversion | structured | ES, Hamming + 0.1 · syndrome | 8 | 0 | - | - | 1.00 | 0 |
| Nim{12, UInt16} | 12 | 6 | inversion | structured | ES, Hamming + 1.0 · syndrome | 8 | 0 | - | - | 0.99 | 0 |
| Nim{12, UInt16} | 12 | 6 | inversion | structured | ES, degree fitness (data-free) | 8 | 0 | - | - | 1.00 | 0 |
| Nim{12, UInt16} | 12 | 6 | inversion | structured | random search, Hamming loss | 8 | 0 | - | - | 0.99 | 0 |
| Nim{12, UInt16} | 12 | 6 | gate | generic | ES, mismatch loss | 8 | 0 | - | - | 0.74 | 0 |
| Nim{12, UInt16} | 12 | 6 | gate | generic | ES, Hamming loss | 8 | 0 | - | - | 0.92 | 0 |
| Nim{12, UInt16} | 12 | 6 | gate | generic | ES, Hamming + 0.1 · syndrome | 8 | 0 | - | - | 0.92 | 0 |
| Nim{12, UInt16} | 12 | 6 | gate | generic | ES, Hamming + 1.0 · syndrome | 8 | 0 | - | - | 0.93 | 0 |
| Nim{12, UInt16} | 12 | 6 | gate | generic | ES, degree fitness (data-free) | 8 | 0 | - | - | 1.00 | 0 |
| Nim{12, UInt16} | 12 | 6 | gate | generic | random search, Hamming loss | 8 | 0 | - | - | 0.98 | 0 |
| Nim{12, UInt16} | 12 | 6 | gate | structured | ES, mismatch loss | 8 | 0 | - | - | 0.76 | 0 |
| Nim{12, UInt16} | 12 | 6 | gate | structured | ES, Hamming loss | 8 | 0 | - | - | 0.89 | 0 |
| Nim{12, UInt16} | 12 | 6 | gate | structured | ES, Hamming + 0.1 · syndrome | 8 | 0 | - | - | 0.89 | 0 |
| Nim{12, UInt16} | 12 | 6 | gate | structured | ES, Hamming + 1.0 · syndrome | 8 | 0 | - | - | 0.96 | 0 |
| Nim{12, UInt16} | 12 | 6 | gate | structured | ES, degree fitness (data-free) | 8 | 0 | - | - | 0.99 | 0 |
| Nim{12, UInt16} | 12 | 6 | gate | structured | random search, Hamming loss | 8 | 0 | - | - | 0.99 | 0 |

## The landscape: mean Hamming loss after k flip attempts (repeats can cancel) (all of F as the sample set, gate at d = n/2)

`random` is the loss of an independent uniform layer, `total` = n · 2^n the loss of an unrelated bit string; a searchable landscape needs the loss at small k well below `random`.

| field | activation | total | k = 1 | 2 | 3 | 4 | 5 | 6 | random |
|---|---|---|---|---|---|---|---|---|---|
| GF16 | inversion | 64 | 21 | 21 | 27 | 29 | 28 | 29 | 32 |
| GF16 | gate | 64 | 7 | 13 | 15 | 16 | 18 | 19 | 22 |
| Nim{6, UInt8} | inversion | 384 | 100 | 141 | 155 | 170 | 180 | 184 | 192 |
| Nim{6, UInt8} | gate | 384 | 50 | 71 | 105 | 121 | 131 | 140 | 185 |
| GF256 | inversion | 2048 | 575 | 718 | 835 | 895 | 919 | 980 | 1024 |
| GF256 | gate | 2048 | 125 | 215 | 298 | 365 | 436 | 482 | 800 |
| Nim{12, UInt16} | inversion | 49152 | 13180 | 17788 | 20498 | 22428 | 23037 | 23338 | 24582 |
| Nim{12, UInt16} | gate | 49152 | 2125 | 3968 | 5530 | 6746 | 7834 | 8781 | 19955 |
