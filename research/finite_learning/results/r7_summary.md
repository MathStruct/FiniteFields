# R7 summary (exhaustive over each field; 20 random maps per randomized row; 11.6 s)

## 1. Value range of w_d = syndrome_weight(⋅, d)

supp: coordinates on which W = φ_d(F) is not identically zero; merged: classes of ≥ 2 coordinates that agree on W; step: max |w_d(x ⊻ e_i) − w_d(x)|.

| field | encoding | n | d | n − d | values | gaps | supp | merged | step |
|---|---|---|---|---|---|---|---|---|---|
| Nim{6, UInt8} | rank | 6 | 1 | 5 | 0–5 | none | 5 | 0 | 3 |
| Nim{6, UInt8} | rank | 6 | 2 | 4 | 0–4 | none | 4 | 0 | 2 |
| Nim{6, UInt8} | rank | 6 | 3 | 3 | 0–4 | none | 5 | 1 | 3 |
| Nim{6, UInt8} | rank | 6 | 6 | 0 | 0–0 | none | 0 | 0 | 0 |
| GF256 | rank | 8 | 1 | 7 | 0–7 | none | 7 | 0 | 5 |
| GF256 | rank | 8 | 2 | 6 | 0–6 | none | 6 | 0 | 4 |
| GF256 | rank | 8 | 4 | 4 | 0–4 | none | 4 | 0 | 1 |
| GF256 | rank | 8 | 8 | 0 | 0–0 | none | 0 | 0 | 0 |
| Nim{12, UInt16} | rank | 12 | 1 | 11 | 0–11 | none | 11 | 0 | 4 |
| Nim{12, UInt16} | rank | 12 | 2 | 10 | 0–10 | none | 10 | 0 | 3 |
| Nim{12, UInt16} | rank | 12 | 3 | 9 | 0–10 | none | 11 | 1 | 4 |
| Nim{12, UInt16} | rank | 12 | 4 | 8 | 0–8 | none | 8 | 0 | 2 |
| Nim{12, UInt16} | rank | 12 | 6 | 6 | 0–6 | none | 6 | 0 | 1 |
| Nim{12, UInt16} | rank | 12 | 12 | 0 | 0–0 | none | 0 | 0 | 0 |
| PolyElement{6, UInt8, 0x1b} | conway | 6 | 1 | 5 | 0–5 | none | 5 | 0 | 4 |
| PolyElement{6, UInt8, 0x1b} | conway | 6 | 2 | 4 | 0–4 | 1, 3 | 5 | 0 | 4 |
| PolyElement{6, UInt8, 0x1b} | conway | 6 | 3 | 3 | 0–4 | none | 5 | 1 | 4 |
| PolyElement{6, UInt8, 0x1b} | conway | 6 | 6 | 0 | 0–0 | none | 0 | 0 | 0 |
| PolyElement{8, UInt8, 0x1d} | conway | 8 | 1 | 7 | 0–7 | none | 7 | 0 | 4 |
| PolyElement{8, UInt8, 0x1d} | conway | 8 | 2 | 6 | 0–6 | none | 7 | 0 | 6 |
| PolyElement{8, UInt8, 0x1d} | conway | 8 | 4 | 4 | 0–6 | none | 7 | 2 | 6 |
| PolyElement{8, UInt8, 0x1d} | conway | 8 | 8 | 0 | 0–0 | none | 0 | 0 | 0 |
| PolyElement{12, UInt16, 0x00eb} | conway | 12 | 1 | 11 | 0–12 | none | 12 | 0 | 9 |
| PolyElement{12, UInt16, 0x00eb} | conway | 12 | 2 | 10 | 0–12 | none | 12 | 0 | 7 |
| PolyElement{12, UInt16, 0x00eb} | conway | 12 | 3 | 9 | 0–11 | none | 12 | 0 | 8 |
| PolyElement{12, UInt16, 0x00eb} | conway | 12 | 4 | 8 | 0–11 | 1 | 12 | 0 | 9 |
| PolyElement{12, UInt16, 0x00eb} | conway | 12 | 6 | 6 | 0–9 | 2 | 12 | 0 | 9 |
| PolyElement{12, UInt16, 0x00eb} | conway | 12 | 12 | 0 | 0–0 | none | 0 | 0 | 0 |

## 2. Single-bit neighbour correlation of g = w_d ∘ T

ρ: Pearson correlation of (g(x), g(x ⊻ e_i)) over all x, i; mean ± sd over the sampled maps, [min, max]. formula: max |ρ − exact formula| (F_2-affine rows). E[ρ] over random F_2-affine maps is −1/(2^n − 1) exactly.

| field | n | d | map | ρ mean | ρ sd | ρ min | ρ max | formula dev | max step | mean step |
|---|---|---|---|---|---|---|---|---|---|---|
| Nim{6, UInt8} | 6 | 1 | identity | 0.333 | 0.000 | 0.333 | 0.333 | 2.8e-16 | 3 | 0.917 |
| Nim{6, UInt8} | 6 | 1 | E-affine a*x+b, a in E | 0.333 | 0.000 | 0.333 | 0.333 | – | 3 | 0.917 |
| Nim{6, UInt8} | 6 | 1 | F-affine a*x+b, a in F | -0.047 | 0.152 | -0.267 | 0.333 | – | 5 | 1.261 |
| Nim{6, UInt8} | 6 | 1 | F2-affine Lx+b | -0.020 | 0.161 | -0.333 | 0.400 | 2.8e-16 | 5 | 1.253 |
| Nim{6, UInt8} | 6 | 1 | inversion | -0.029 | 0.000 | -0.029 | -0.029 | – | 4 | 1.198 |
| Nim{6, UInt8} | 6 | 1 | inversion of F2-affine | -0.010 | 0.069 | -0.138 | 0.100 | – | 5 | 1.237 |
| Nim{6, UInt8} | 6 | 1 | random permutation | -0.026 | 0.062 | -0.167 | 0.054 | – | 5 | 1.249 |
| Nim{6, UInt8} | 6 | 2 | identity | 0.500 | 0.000 | 0.500 | 0.500 | 0.0e+00 | 2 | 0.667 |
| Nim{6, UInt8} | 6 | 2 | E-affine a*x+b, a in E | 0.554 | 0.041 | 0.500 | 0.583 | – | 2 | 0.667 |
| Nim{6, UInt8} | 6 | 2 | F-affine a*x+b, a in F | 0.087 | 0.371 | -0.417 | 0.583 | – | 4 | 1.042 |
| Nim{6, UInt8} | 6 | 2 | F2-affine Lx+b | 0.042 | 0.139 | -0.167 | 0.250 | 3.1e-16 | 4 | 1.079 |
| Nim{6, UInt8} | 6 | 2 | inversion | 0.021 | 0.000 | 0.021 | 0.021 | – | 4 | 1.083 |
| Nim{6, UInt8} | 6 | 2 | inversion of F2-affine | -0.026 | 0.065 | -0.156 | 0.094 | – | 4 | 1.120 |
| Nim{6, UInt8} | 6 | 2 | random permutation | -0.035 | 0.080 | -0.151 | 0.130 | – | 4 | 1.126 |
| Nim{6, UInt8} | 6 | 3 | identity | 0.286 | 0.000 | 0.286 | 0.286 | 5.6e-17 | 3 | 1.167 |
| Nim{6, UInt8} | 6 | 3 | E-affine a*x+b, a in E | 0.038 | 0.210 | -0.190 | 0.381 | – | 4 | 1.367 |
| Nim{6, UInt8} | 6 | 3 | F-affine a*x+b, a in F | -0.079 | 0.197 | -0.429 | 0.238 | – | 4 | 1.529 |
| Nim{6, UInt8} | 6 | 3 | F2-affine Lx+b | 0.040 | 0.231 | -0.381 | 0.381 | 2.2e-16 | 4 | 1.412 |
| Nim{6, UInt8} | 6 | 3 | inversion | 0.137 | 0.000 | 0.137 | 0.137 | – | 4 | 1.302 |
| Nim{6, UInt8} | 6 | 3 | inversion of F2-affine | -0.013 | 0.087 | -0.164 | 0.149 | – | 4 | 1.446 |
| Nim{6, UInt8} | 6 | 3 | random permutation | -0.004 | 0.071 | -0.134 | 0.104 | – | 4 | 1.453 |
| GF256 | 8 | 1 | identity | 0.429 | 0.000 | 0.429 | 0.429 | 5.6e-17 | 5 | 1.047 |
| GF256 | 8 | 1 | E-affine a*x+b, a in E | 0.429 | 0.000 | 0.429 | 0.429 | – | 5 | 1.047 |
| GF256 | 8 | 1 | F-affine a*x+b, a in F | -0.016 | 0.153 | -0.250 | 0.321 | – | 7 | 1.490 |
| GF256 | 8 | 1 | F2-affine Lx+b | 0.012 | 0.127 | -0.179 | 0.286 | 3.5e-17 | 6 | 1.456 |
| GF256 | 8 | 1 | inversion | 0.075 | 0.000 | 0.075 | 0.075 | – | 7 | 1.408 |
| GF256 | 8 | 1 | inversion of F2-affine | 0.003 | 0.029 | -0.055 | 0.049 | – | 7 | 1.462 |
| GF256 | 8 | 1 | random permutation | 0.002 | 0.024 | -0.065 | 0.036 | – | 7 | 1.473 |
| GF256 | 8 | 2 | identity | 0.458 | 0.000 | 0.458 | 0.458 | 0.0e+00 | 4 | 0.875 |
| GF256 | 8 | 2 | E-affine a*x+b, a in E | 0.335 | 0.094 | 0.250 | 0.458 | – | 5 | 0.946 |
| GF256 | 8 | 2 | F-affine a*x+b, a in F | 0.050 | 0.149 | -0.292 | 0.333 | – | 6 | 1.345 |
| GF256 | 8 | 2 | F2-affine Lx+b | -0.015 | 0.111 | -0.208 | 0.167 | 2.8e-17 | 6 | 1.358 |
| GF256 | 8 | 2 | inversion | 0.043 | 0.000 | 0.043 | 0.043 | – | 5 | 1.332 |
| GF256 | 8 | 2 | inversion of F2-affine | 0.005 | 0.038 | -0.068 | 0.077 | – | 6 | 1.352 |
| GF256 | 8 | 2 | random permutation | -0.005 | 0.027 | -0.072 | 0.031 | – | 6 | 1.360 |
| GF256 | 8 | 4 | identity | 0.750 | 0.000 | 0.750 | 0.750 | 0.0e+00 | 1 | 0.500 |
| GF256 | 8 | 4 | E-affine a*x+b, a in E | 0.456 | 0.133 | 0.312 | 0.750 | – | 4 | 0.581 |
| GF256 | 8 | 4 | F-affine a*x+b, a in F | -0.078 | 0.146 | -0.375 | 0.125 | – | 4 | 1.178 |
| GF256 | 8 | 4 | F2-affine Lx+b | 0.019 | 0.177 | -0.250 | 0.312 | 0.0e+00 | 4 | 1.081 |
| GF256 | 8 | 4 | inversion | 0.133 | 0.000 | 0.133 | 0.133 | – | 4 | 0.990 |
| GF256 | 8 | 4 | inversion of F2-affine | 0.006 | 0.044 | -0.059 | 0.072 | – | 4 | 1.093 |
| GF256 | 8 | 4 | random permutation | -0.004 | 0.036 | -0.059 | 0.048 | – | 4 | 1.097 |
| Nim{12, UInt16} | 12 | 1 | identity | 0.591 | 0.000 | 0.591 | 0.591 | 1.1e-16 | 4 | 1.125 |
| Nim{12, UInt16} | 12 | 1 | E-affine a*x+b, a in E | 0.591 | 0.000 | 0.591 | 0.591 | – | 4 | 1.125 |
| Nim{12, UInt16} | 12 | 1 | F-affine a*x+b, a in F | -0.020 | 0.073 | -0.152 | 0.152 | – | 10 | 1.862 |
| Nim{12, UInt16} | 12 | 1 | F2-affine Lx+b | 0.020 | 0.081 | -0.197 | 0.167 | 4.7e-16 | 9 | 1.835 |
| Nim{12, UInt16} | 12 | 1 | inversion | 0.023 | 0.000 | 0.023 | 0.023 | – | 9 | 1.824 |
| Nim{12, UInt16} | 12 | 1 | inversion of F2-affine | -0.000 | 0.007 | -0.011 | 0.014 | – | 10 | 1.850 |
| Nim{12, UInt16} | 12 | 1 | random permutation | -0.002 | 0.008 | -0.018 | 0.008 | – | 10 | 1.851 |
| Nim{12, UInt16} | 12 | 2 | identity | 0.667 | 0.000 | 0.667 | 0.667 | 5.6e-16 | 3 | 1.000 |
| Nim{12, UInt16} | 12 | 2 | E-affine a*x+b, a in E | 0.690 | 0.016 | 0.667 | 0.700 | – | 3 | 0.942 |
| Nim{12, UInt16} | 12 | 2 | F-affine a*x+b, a in F | 0.067 | 0.225 | -0.233 | 0.600 | – | 9 | 1.684 |
| Nim{12, UInt16} | 12 | 2 | F2-affine Lx+b | -0.044 | 0.068 | -0.167 | 0.083 | 5.1e-16 | 9 | 1.790 |
| Nim{12, UInt16} | 12 | 2 | inversion | 0.034 | 0.000 | 0.034 | 0.034 | – | 9 | 1.731 |
| Nim{12, UInt16} | 12 | 2 | inversion of F2-affine | 0.000 | 0.005 | -0.010 | 0.010 | – | 10 | 1.762 |
| Nim{12, UInt16} | 12 | 2 | random permutation | -0.004 | 0.007 | -0.015 | 0.006 | – | 9 | 1.766 |
| Nim{12, UInt16} | 12 | 3 | identity | 0.577 | 0.000 | 0.577 | 0.577 | 0.0e+00 | 4 | 1.250 |
| Nim{12, UInt16} | 12 | 3 | E-affine a*x+b, a in E | 0.360 | 0.128 | 0.192 | 0.577 | – | 8 | 1.534 |
| Nim{12, UInt16} | 12 | 3 | F-affine a*x+b, a in F | 0.028 | 0.086 | -0.090 | 0.269 | – | 9 | 1.983 |
| Nim{12, UInt16} | 12 | 3 | F2-affine Lx+b | -0.024 | 0.153 | -0.333 | 0.231 | 3.9e-16 | 10 | 2.041 |
| Nim{12, UInt16} | 12 | 3 | inversion | 0.027 | 0.000 | 0.027 | 0.027 | – | 9 | 1.994 |
| Nim{12, UInt16} | 12 | 3 | inversion of F2-affine | -0.001 | 0.004 | -0.013 | 0.006 | – | 10 | 2.020 |
| Nim{12, UInt16} | 12 | 3 | random permutation | 0.001 | 0.006 | -0.011 | 0.011 | – | 10 | 2.019 |
| Nim{12, UInt16} | 12 | 4 | identity | 0.750 | 0.000 | 0.750 | 0.750 | 0.0e+00 | 2 | 0.667 |
| Nim{12, UInt16} | 12 | 4 | E-affine a*x+b, a in E | 0.642 | 0.104 | 0.542 | 0.792 | – | 4 | 0.787 |
| Nim{12, UInt16} | 12 | 4 | F-affine a*x+b, a in F | -0.102 | 0.199 | -0.333 | 0.417 | – | 8 | 1.650 |
| Nim{12, UInt16} | 12 | 4 | F2-affine Lx+b | -0.000 | 0.073 | -0.146 | 0.125 | 6.0e-16 | 8 | 1.567 |
| Nim{12, UInt16} | 12 | 4 | inversion | 0.013 | 0.000 | 0.013 | 0.013 | – | 8 | 1.560 |
| Nim{12, UInt16} | 12 | 4 | inversion of F2-affine | -0.000 | 0.006 | -0.007 | 0.014 | – | 8 | 1.572 |
| Nim{12, UInt16} | 12 | 4 | random permutation | -0.001 | 0.007 | -0.019 | 0.010 | – | 8 | 1.573 |
| Nim{12, UInt16} | 12 | 6 | identity | 0.833 | 0.000 | 0.833 | 0.833 | 0.0e+00 | 1 | 0.500 |
| Nim{12, UInt16} | 12 | 6 | E-affine a*x+b, a in E | 0.499 | 0.160 | 0.278 | 0.778 | – | 6 | 0.683 |
| Nim{12, UInt16} | 12 | 6 | F-affine a*x+b, a in F | 0.063 | 0.235 | -0.444 | 0.556 | – | 6 | 1.305 |
| Nim{12, UInt16} | 12 | 6 | F2-affine Lx+b | -0.014 | 0.126 | -0.167 | 0.250 | 4.2e-16 | 6 | 1.371 |
| Nim{12, UInt16} | 12 | 6 | inversion | 0.065 | 0.000 | 0.065 | 0.065 | – | 6 | 1.305 |
| Nim{12, UInt16} | 12 | 6 | inversion of F2-affine | -0.001 | 0.006 | -0.011 | 0.010 | – | 6 | 1.354 |
| Nim{12, UInt16} | 12 | 6 | random permutation | -0.002 | 0.006 | -0.016 | 0.009 | – | 6 | 1.355 |
| PolyElement{6, UInt8, 0x1b} | 6 | 1 | identity | 0.133 | 0.000 | 0.133 | 0.133 | 2.5e-16 | 4 | 1.000 |
| PolyElement{6, UInt8, 0x1b} | 6 | 1 | E-affine a*x+b, a in E | 0.133 | 0.000 | 0.133 | 0.133 | – | 4 | 1.000 |
| PolyElement{6, UInt8, 0x1b} | 6 | 1 | F-affine a*x+b, a in F | -0.037 | 0.144 | -0.333 | 0.133 | – | 5 | 1.272 |
| PolyElement{6, UInt8, 0x1b} | 6 | 1 | F2-affine Lx+b | 0.017 | 0.148 | -0.200 | 0.267 | 2.8e-16 | 5 | 1.208 |
| PolyElement{6, UInt8, 0x1b} | 6 | 1 | inversion | 0.000 | 0.000 | 0.000 | 0.000 | – | 5 | 1.260 |
| PolyElement{6, UInt8, 0x1b} | 6 | 1 | inversion of F2-affine | -0.016 | 0.059 | -0.096 | 0.117 | – | 5 | 1.245 |
| PolyElement{6, UInt8, 0x1b} | 6 | 1 | random permutation | -0.035 | 0.083 | -0.183 | 0.129 | – | 5 | 1.255 |
| PolyElement{6, UInt8, 0x1b} | 6 | 2 | identity | 0.067 | 0.000 | 0.067 | 0.067 | 2.4e-16 | 4 | 1.000 |
| PolyElement{6, UInt8, 0x1b} | 6 | 2 | E-affine a*x+b, a in E | 0.100 | 0.183 | -0.067 | 0.333 | – | 4 | 0.979 |
| PolyElement{6, UInt8, 0x1b} | 6 | 2 | F-affine a*x+b, a in F | 0.093 | 0.192 | -0.333 | 0.333 | – | 4 | 1.021 |
| PolyElement{6, UInt8, 0x1b} | 6 | 2 | F2-affine Lx+b | -0.073 | 0.176 | -0.467 | 0.200 | 2.8e-16 | 4 | 1.158 |
| PolyElement{6, UInt8, 0x1b} | 6 | 2 | inversion | 0.033 | 0.000 | 0.033 | 0.033 | – | 4 | 1.083 |
| PolyElement{6, UInt8, 0x1b} | 6 | 2 | inversion of F2-affine | -0.006 | 0.068 | -0.133 | 0.100 | – | 4 | 1.104 |
| PolyElement{6, UInt8, 0x1b} | 6 | 2 | random permutation | -0.023 | 0.075 | -0.233 | 0.100 | – | 4 | 1.123 |
| PolyElement{6, UInt8, 0x1b} | 6 | 3 | identity | -0.095 | 0.000 | -0.095 | -0.095 | 1.7e-16 | 4 | 1.417 |
| PolyElement{6, UInt8, 0x1b} | 6 | 3 | E-affine a*x+b, a in E | 0.069 | 0.185 | -0.190 | 0.333 | – | 4 | 1.354 |
| PolyElement{6, UInt8, 0x1b} | 6 | 3 | F-affine a*x+b, a in F | -0.026 | 0.210 | -0.381 | 0.333 | – | 4 | 1.471 |
| PolyElement{6, UInt8, 0x1b} | 6 | 3 | F2-affine Lx+b | 0.021 | 0.247 | -0.429 | 0.524 | 1.9e-16 | 4 | 1.417 |
| PolyElement{6, UInt8, 0x1b} | 6 | 3 | inversion | 0.060 | 0.000 | 0.060 | 0.060 | – | 4 | 1.406 |
| PolyElement{6, UInt8, 0x1b} | 6 | 3 | inversion of F2-affine | -0.004 | 0.145 | -0.226 | 0.274 | – | 4 | 1.441 |
| PolyElement{6, UInt8, 0x1b} | 6 | 3 | random permutation | -0.016 | 0.063 | -0.125 | 0.143 | – | 4 | 1.467 |
| PolyElement{8, UInt8, 0x1d} | 8 | 1 | identity | 0.286 | 0.000 | 0.286 | 0.286 | 0.0e+00 | 4 | 1.125 |
| PolyElement{8, UInt8, 0x1d} | 8 | 1 | E-affine a*x+b, a in E | 0.286 | 0.000 | 0.286 | 0.286 | – | 4 | 1.125 |
| PolyElement{8, UInt8, 0x1d} | 8 | 1 | F-affine a*x+b, a in F | -0.025 | 0.155 | -0.321 | 0.250 | – | 7 | 1.488 |
| PolyElement{8, UInt8, 0x1d} | 8 | 1 | F2-affine Lx+b | 0.039 | 0.139 | -0.214 | 0.250 | 2.8e-17 | 6 | 1.432 |
| PolyElement{8, UInt8, 0x1d} | 8 | 1 | inversion | 0.004 | 0.000 | 0.004 | 0.004 | – | 6 | 1.451 |
| PolyElement{8, UInt8, 0x1d} | 8 | 1 | inversion of F2-affine | -0.009 | 0.032 | -0.060 | 0.041 | – | 7 | 1.474 |
| PolyElement{8, UInt8, 0x1d} | 8 | 1 | random permutation | -0.011 | 0.024 | -0.065 | 0.027 | – | 7 | 1.480 |
| PolyElement{8, UInt8, 0x1d} | 8 | 2 | identity | 0.107 | 0.000 | 0.107 | 0.107 | 1.4e-17 | 6 | 1.297 |
| PolyElement{8, UInt8, 0x1d} | 8 | 2 | E-affine a*x+b, a in E | 0.102 | 0.037 | 0.071 | 0.179 | – | 6 | 1.302 |
| PolyElement{8, UInt8, 0x1d} | 8 | 2 | F-affine a*x+b, a in F | 0.000 | 0.100 | -0.143 | 0.179 | – | 6 | 1.463 |
| PolyElement{8, UInt8, 0x1d} | 8 | 2 | F2-affine Lx+b | -0.020 | 0.114 | -0.286 | 0.179 | 2.8e-17 | 6 | 1.475 |
| PolyElement{8, UInt8, 0x1d} | 8 | 2 | inversion | -0.003 | 0.000 | -0.003 | -0.003 | – | 6 | 1.473 |
| PolyElement{8, UInt8, 0x1d} | 8 | 2 | inversion of F2-affine | -0.005 | 0.020 | -0.041 | 0.044 | – | 6 | 1.473 |
| PolyElement{8, UInt8, 0x1d} | 8 | 2 | random permutation | -0.016 | 0.033 | -0.081 | 0.053 | – | 6 | 1.477 |
| PolyElement{8, UInt8, 0x1d} | 8 | 4 | identity | 0.045 | 0.000 | 0.045 | 0.045 | 1.4e-17 | 6 | 1.719 |
| PolyElement{8, UInt8, 0x1d} | 8 | 4 | E-affine a*x+b, a in E | 0.035 | 0.164 | -0.386 | 0.250 | – | 6 | 1.775 |
| PolyElement{8, UInt8, 0x1d} | 8 | 4 | F-affine a*x+b, a in F | -0.034 | 0.140 | -0.273 | 0.205 | – | 6 | 1.908 |
| PolyElement{8, UInt8, 0x1d} | 8 | 4 | F2-affine Lx+b | 0.089 | 0.203 | -0.205 | 0.477 | 5.6e-17 | 6 | 1.775 |
| PolyElement{8, UInt8, 0x1d} | 8 | 4 | inversion | 0.012 | 0.000 | 0.012 | 0.012 | – | 6 | 1.842 |
| PolyElement{8, UInt8, 0x1d} | 8 | 4 | inversion of F2-affine | 0.005 | 0.038 | -0.052 | 0.074 | – | 6 | 1.863 |
| PolyElement{8, UInt8, 0x1d} | 8 | 4 | random permutation | -0.004 | 0.027 | -0.042 | 0.080 | – | 6 | 1.863 |
| PolyElement{12, UInt16, 0x00eb} | 12 | 1 | identity | 0.361 | 0.000 | 0.361 | 0.361 | 7.8e-16 | 9 | 1.393 |
| PolyElement{12, UInt16, 0x00eb} | 12 | 1 | E-affine a*x+b, a in E | 0.361 | 0.000 | 0.361 | 0.361 | – | 9 | 1.393 |
| PolyElement{12, UInt16, 0x00eb} | 12 | 1 | F-affine a*x+b, a in F | -0.004 | 0.087 | -0.111 | 0.153 | – | 11 | 1.936 |
| PolyElement{12, UInt16, 0x00eb} | 12 | 1 | F2-affine Lx+b | -0.002 | 0.048 | -0.083 | 0.097 | 8.3e-16 | 11 | 1.922 |
| PolyElement{12, UInt16, 0x00eb} | 12 | 1 | inversion | 0.003 | 0.000 | 0.003 | 0.003 | – | 10 | 1.923 |
| PolyElement{12, UInt16, 0x00eb} | 12 | 1 | inversion of F2-affine | -0.000 | 0.008 | -0.019 | 0.013 | – | 11 | 1.926 |
| PolyElement{12, UInt16, 0x00eb} | 12 | 1 | random permutation | -0.002 | 0.006 | -0.012 | 0.006 | – | 11 | 1.928 |
| PolyElement{12, UInt16, 0x00eb} | 12 | 2 | identity | 0.250 | 0.000 | 0.250 | 0.250 | 0.0e+00 | 7 | 1.578 |
| PolyElement{12, UInt16, 0x00eb} | 12 | 2 | E-affine a*x+b, a in E | 0.200 | 0.036 | 0.167 | 0.250 | – | 9 | 1.656 |
| PolyElement{12, UInt16, 0x00eb} | 12 | 2 | F-affine a*x+b, a in F | -0.020 | 0.074 | -0.153 | 0.139 | – | 11 | 1.948 |
| PolyElement{12, UInt16, 0x00eb} | 12 | 2 | F2-affine Lx+b | 0.031 | 0.079 | -0.111 | 0.167 | 8.3e-16 | 10 | 1.905 |
| PolyElement{12, UInt16, 0x00eb} | 12 | 2 | inversion | 0.001 | 0.000 | 0.001 | 0.001 | – | 9 | 1.926 |
| PolyElement{12, UInt16, 0x00eb} | 12 | 2 | inversion of F2-affine | -0.002 | 0.006 | -0.012 | 0.012 | – | 12 | 1.930 |
| PolyElement{12, UInt16, 0x00eb} | 12 | 2 | random permutation | -0.000 | 0.005 | -0.010 | 0.014 | – | 12 | 1.927 |
| PolyElement{12, UInt16, 0x00eb} | 12 | 3 | identity | 0.181 | 0.000 | 0.181 | 0.181 | 7.8e-16 | 8 | 1.651 |
| PolyElement{12, UInt16, 0x00eb} | 12 | 3 | E-affine a*x+b, a in E | 0.094 | 0.075 | -0.028 | 0.181 | – | 9 | 1.757 |
| PolyElement{12, UInt16, 0x00eb} | 12 | 3 | F-affine a*x+b, a in F | -0.045 | 0.084 | -0.208 | 0.153 | – | 11 | 1.962 |
| PolyElement{12, UInt16, 0x00eb} | 12 | 3 | F2-affine Lx+b | -0.018 | 0.079 | -0.222 | 0.125 | 8.0e-16 | 10 | 1.950 |
| PolyElement{12, UInt16, 0x00eb} | 12 | 3 | inversion | -0.001 | 0.000 | -0.001 | -0.001 | – | 11 | 1.930 |
| PolyElement{12, UInt16, 0x00eb} | 12 | 3 | inversion of F2-affine | -0.003 | 0.007 | -0.016 | 0.013 | – | 11 | 1.930 |
| PolyElement{12, UInt16, 0x00eb} | 12 | 3 | random permutation | -0.001 | 0.006 | -0.012 | 0.010 | – | 11 | 1.927 |
| PolyElement{12, UInt16, 0x00eb} | 12 | 4 | identity | 0.139 | 0.000 | 0.139 | 0.139 | 7.8e-16 | 9 | 1.712 |
| PolyElement{12, UInt16, 0x00eb} | 12 | 4 | E-affine a*x+b, a in E | 0.128 | 0.064 | -0.028 | 0.181 | – | 11 | 1.716 |
| PolyElement{12, UInt16, 0x00eb} | 12 | 4 | F-affine a*x+b, a in F | -0.031 | 0.087 | -0.167 | 0.111 | – | 11 | 1.956 |
| PolyElement{12, UInt16, 0x00eb} | 12 | 4 | F2-affine Lx+b | 0.009 | 0.101 | -0.125 | 0.222 | 8.2e-16 | 10 | 1.903 |
| PolyElement{12, UInt16, 0x00eb} | 12 | 4 | inversion | -0.003 | 0.000 | -0.003 | -0.003 | – | 10 | 1.918 |
| PolyElement{12, UInt16, 0x00eb} | 12 | 4 | inversion of F2-affine | -0.000 | 0.004 | -0.008 | 0.006 | – | 11 | 1.918 |
| PolyElement{12, UInt16, 0x00eb} | 12 | 4 | random permutation | -0.001 | 0.007 | -0.013 | 0.013 | – | 11 | 1.917 |
| PolyElement{12, UInt16, 0x00eb} | 12 | 6 | identity | 0.083 | 0.000 | 0.083 | 0.083 | 0.0e+00 | 9 | 1.708 |
| PolyElement{12, UInt16, 0x00eb} | 12 | 6 | E-affine a*x+b, a in E | 0.059 | 0.070 | -0.042 | 0.167 | – | 9 | 1.746 |
| PolyElement{12, UInt16, 0x00eb} | 12 | 6 | F-affine a*x+b, a in F | 0.006 | 0.111 | -0.181 | 0.250 | – | 9 | 1.859 |
| PolyElement{12, UInt16, 0x00eb} | 12 | 6 | F2-affine Lx+b | 0.003 | 0.087 | -0.139 | 0.139 | 8.3e-16 | 9 | 1.868 |
| PolyElement{12, UInt16, 0x00eb} | 12 | 6 | inversion | 0.021 | 0.000 | 0.021 | 0.021 | – | 9 | 1.844 |
| PolyElement{12, UInt16, 0x00eb} | 12 | 6 | inversion of F2-affine | 0.001 | 0.008 | -0.010 | 0.014 | – | 9 | 1.861 |
| PolyElement{12, UInt16, 0x00eb} | 12 | 6 | random permutation | -0.000 | 0.005 | -0.010 | 0.009 | – | 9 | 1.860 |

## 3. Nimber high-bit length ℓ_j on GF256, before and after inversion

| j | level 2^j | ρ(ℓ_j) | max step | ρ(ℓ_j ∘ inv) | max step |
|---|---|---|---|---|---|
| 0 | 1 | 0.645 | 7 | 0.232 | 7 |
| 1 | 2 | 0.654 | 6 | 0.228 | 6 |
| 2 | 4 | 0.684 | 4 | 0.181 | 4 |
