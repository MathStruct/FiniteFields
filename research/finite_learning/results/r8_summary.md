# R8 summary (exhaustive over each field; 20 random maps per randomized row; 8.0 s)

## 1. The transverse gate σ_trans (J14, default g(c) = c & (c >> 1))

m = n − d transverse coordinates; image: |σ_trans(F)|; w, w′: mean transverse weight off E before/after one step; steps: applications until E (max, mean off E); syn ≤ / syn <: fraction of x ∉ E whose syndrome weight w_d (R7) does not increase / strictly decreases under one step, Δsyn its mean change; inv <: fraction of x ∉ E whose transverse weight strictly decreases under inversion, Δinv the mean change.

| field | encoding | n | d | complement | m | image | w | w′ | steps max | steps mean | syn ≤ | syn < | Δsyn | inv < | Δinv |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| Nim{6, UInt8} | rank | 6 | 2 | trace | 4 | 28 | 2.13 | 0.80 | 4 | 1.80 | 0.93 | 0.73 | -1.33 | 0.40 | +0.00 |
| Nim{6, UInt8} | rank | 6 | 3 | coordinate | 3 | 32 | 1.71 | 0.57 | 3 | 1.57 | 1.00 | 0.71 | -1.71 | 0.29 | +0.00 |
| GF256 | rank | 8 | 1 | coordinate | 7 | 74 | 3.53 | 1.51 | 7 | 2.36 | 0.89 | 0.72 | -1.57 | 0.39 | +0.00 |
| GF256 | rank | 8 | 2 | coordinate | 6 | 84 | 3.05 | 1.27 | 6 | 2.19 | 0.92 | 0.73 | -1.33 | 0.37 | +0.00 |
| GF256 | rank | 8 | 4 | coordinate | 4 | 112 | 2.13 | 0.80 | 4 | 1.80 | 1.00 | 1.00 | -1.33 | 0.38 | +0.00 |
| Nim{12, UInt16} | rank | 12 | 4 | trace | 8 | 1040 | 4.02 | 1.76 | 8 | 2.52 | 0.91 | 0.78 | -2.01 | 0.41 | +0.00 |
| Nim{12, UInt16} | rank | 12 | 6 | coordinate | 6 | 1344 | 3.05 | 1.27 | 6 | 2.19 | 1.00 | 1.00 | -1.78 | 0.39 | +0.00 |
| PolyElement{6, UInt8, 0x1b} | conway | 6 | 2 | trace | 4 | 28 | 2.13 | 0.80 | 4 | 1.80 | 0.93 | 0.60 | -1.47 | 0.40 | +0.00 |
| PolyElement{6, UInt8, 0x1b} | conway | 6 | 3 | coordinate | 3 | 32 | 1.71 | 0.57 | 3 | 1.57 | 0.57 | 0.57 | -1.43 | 0.32 | +0.00 |
| PolyElement{8, UInt8, 0x1d} | conway | 8 | 4 | coordinate | 4 | 112 | 2.13 | 0.80 | 4 | 1.80 | 0.73 | 0.60 | -1.33 | 0.36 | +0.00 |

## 2. Contraction tables (rows: transverse weight w; entries: mean w′ after one step, and the count)

- Nim{6, UInt8}, d = 2: w=0: 0.00 (4); w=1: 0.00 (16); w=2: 0.50 (24); w=3: 1.50 (16); w=4: 3.00 (4)
- Nim{6, UInt8}, d = 3: w=0: 0.00 (8); w=1: 0.00 (24); w=2: 0.67 (24); w=3: 2.00 (8)
- GF256, d = 1: w=0: 0.00 (2); w=1: 0.00 (14); w=2: 0.29 (42); w=3: 0.86 (70); w=4: 1.71 (70); w=5: 2.86 (42); w=6: 4.29 (14); w=7: 6.00 (2)
- GF256, d = 2: w=0: 0.00 (4); w=1: 0.00 (24); w=2: 0.33 (60); w=3: 1.00 (80); w=4: 2.00 (60); w=5: 3.33 (24); w=6: 5.00 (4)
- GF256, d = 4: w=0: 0.00 (16); w=1: 0.00 (64); w=2: 0.50 (96); w=3: 1.50 (64); w=4: 3.00 (16)
- Nim{12, UInt16}, d = 4: w=0: 0.00 (16); w=1: 0.00 (128); w=2: 0.25 (448); w=3: 0.75 (896); w=4: 1.50 (1120); w=5: 2.50 (896); w=6: 3.75 (448); w=7: 5.25 (128); w=8: 7.00 (16)
- Nim{12, UInt16}, d = 6: w=0: 0.00 (64); w=1: 0.00 (384); w=2: 0.33 (960); w=3: 1.00 (1280); w=4: 2.00 (960); w=5: 3.33 (384); w=6: 5.00 (64)
- PolyElement{6, UInt8, 0x1b}, d = 2: w=0: 0.00 (4); w=1: 0.00 (16); w=2: 0.50 (24); w=3: 1.50 (16); w=4: 3.00 (4)
- PolyElement{6, UInt8, 0x1b}, d = 3: w=0: 0.00 (8); w=1: 0.00 (24); w=2: 0.67 (24); w=3: 2.00 (8)
- PolyElement{8, UInt8, 0x1d}, d = 4: w=0: 0.00 (16); w=1: 0.00 (64); w=2: 0.50 (96); w=3: 1.50 (64); w=4: 3.00 (16)

## 3. Algebraic degree of σ_trans^t, t = 1 … n − d

| field | n | d | degrees |
|---|---|---|---|
| Nim{6, UInt8} | 6 | 2 | 2, 3, 4, 1 |
| Nim{6, UInt8} | 6 | 3 | 2, 3, 1 |
| GF256 | 8 | 1 | 2, 3, 4, 5, 6, 7, 1 |
| GF256 | 8 | 2 | 2, 3, 4, 5, 6, 1 |
| GF256 | 8 | 4 | 2, 3, 4, 1 |
| Nim{12, UInt16} | 12 | 4 | 2, 3, 4, 5, 6, 7, 8, 1 |
| Nim{12, UInt16} | 12 | 6 | 2, 3, 4, 5, 6, 1 |
| PolyElement{6, UInt8, 0x1b} | 6 | 2 | 2, 3, 4, 1 |
| PolyElement{6, UInt8, 0x1b} | 6 | 3 | 2, 3, 1 |
| PolyElement{8, UInt8, 0x1d} | 8 | 4 | 2, 3, 4, 1 |

## 4. Readout f(x) = N_{F/E}(Ax + b), E = GF(2^4): histogram degree:count

| field | k = n/4 | map | rank L | degrees |
|---|---|---|---|---|
| GF256 | 2 | identity | 8 | 2:1 |
| GF256 | 2 | ax + b, a ∈ F^× | 8 | 2:20 |
| GF256 | 2 | random F_2-affine, full rank | 8 | 2:20 |
| GF256 | 2 | random F_2-affine | 7 | 2:20 |
| GF256 | 2 | random F_2-affine | 6 | 2:20 |
| GF256 | 2 | random F_2-affine | 5 | 2:20 |
| GF256 | 2 | random F_2-affine | 4 | 2:20 |
| GF256 | 2 | random F_2-affine | 3 | 2:20 |
| GF256 | 2 | random F_2-affine | 2 | 1:3 2:17 |
| GF256 | 2 | random F_2-affine | 1 | 1:20 |
| GF256 | 2 | random F_2-affine | 0 | 0:20 |
| Nim{12, UInt16} | 3 | identity | 12 | 3:1 |
| Nim{12, UInt16} | 3 | ax + b, a ∈ F^× | 12 | 3:20 |
| Nim{12, UInt16} | 3 | random F_2-affine, full rank | 12 | 3:20 |
| Nim{12, UInt16} | 3 | random F_2-affine | 11 | 3:20 |
| Nim{12, UInt16} | 3 | random F_2-affine | 10 | 3:20 |
| Nim{12, UInt16} | 3 | random F_2-affine | 9 | 3:20 |
| Nim{12, UInt16} | 3 | random F_2-affine | 8 | 3:20 |
| Nim{12, UInt16} | 3 | random F_2-affine | 7 | 3:20 |
| Nim{12, UInt16} | 3 | random F_2-affine | 6 | 3:20 |
| Nim{12, UInt16} | 3 | random F_2-affine | 5 | 3:20 |
| Nim{12, UInt16} | 3 | random F_2-affine | 4 | 3:20 |
| Nim{12, UInt16} | 3 | random F_2-affine | 3 | 2:2 3:18 |
| Nim{12, UInt16} | 3 | random F_2-affine | 2 | 1:1 2:19 |
| Nim{12, UInt16} | 3 | random F_2-affine | 1 | 0:4 1:16 |
| Nim{12, UInt16} | 3 | random F_2-affine | 0 | 0:20 |
| PolyElement{8, UInt8, 0x1d} | 2 | identity | 8 | 2:1 |
| PolyElement{8, UInt8, 0x1d} | 2 | ax + b, a ∈ F^× | 8 | 2:20 |
| PolyElement{8, UInt8, 0x1d} | 2 | random F_2-affine, full rank | 8 | 2:20 |
| PolyElement{8, UInt8, 0x1d} | 2 | random F_2-affine | 7 | 2:20 |
| PolyElement{8, UInt8, 0x1d} | 2 | random F_2-affine | 6 | 2:20 |
| PolyElement{8, UInt8, 0x1d} | 2 | random F_2-affine | 5 | 2:20 |
| PolyElement{8, UInt8, 0x1d} | 2 | random F_2-affine | 4 | 2:20 |
| PolyElement{8, UInt8, 0x1d} | 2 | random F_2-affine | 3 | 2:20 |
| PolyElement{8, UInt8, 0x1d} | 2 | random F_2-affine | 2 | 1:2 2:18 |
| PolyElement{8, UInt8, 0x1d} | 2 | random F_2-affine | 1 | 1:20 |
| PolyElement{8, UInt8, 0x1d} | 2 | random F_2-affine | 0 | 0:20 |
| PolyElement{12, UInt16, 0x00eb} | 3 | identity | 12 | 3:1 |
| PolyElement{12, UInt16, 0x00eb} | 3 | ax + b, a ∈ F^× | 12 | 3:20 |
| PolyElement{12, UInt16, 0x00eb} | 3 | random F_2-affine, full rank | 12 | 3:20 |
| PolyElement{12, UInt16, 0x00eb} | 3 | random F_2-affine | 11 | 3:20 |
| PolyElement{12, UInt16, 0x00eb} | 3 | random F_2-affine | 10 | 3:20 |
| PolyElement{12, UInt16, 0x00eb} | 3 | random F_2-affine | 9 | 3:20 |
| PolyElement{12, UInt16, 0x00eb} | 3 | random F_2-affine | 8 | 3:20 |
| PolyElement{12, UInt16, 0x00eb} | 3 | random F_2-affine | 7 | 3:20 |
| PolyElement{12, UInt16, 0x00eb} | 3 | random F_2-affine | 6 | 3:20 |
| PolyElement{12, UInt16, 0x00eb} | 3 | random F_2-affine | 5 | 3:20 |
| PolyElement{12, UInt16, 0x00eb} | 3 | random F_2-affine | 4 | 3:20 |
| PolyElement{12, UInt16, 0x00eb} | 3 | random F_2-affine | 3 | 3:20 |
| PolyElement{12, UInt16, 0x00eb} | 3 | random F_2-affine | 2 | 1:2 2:18 |
| PolyElement{12, UInt16, 0x00eb} | 3 | random F_2-affine | 1 | 0:2 1:18 |
| PolyElement{12, UInt16, 0x00eb} | 3 | random F_2-affine | 0 | 0:20 |

## 5. Layered networks on GF256: act(A_t(… act(A_1 x))), random full-rank F_2-affine A_i

| activation | depth | readout | degrees |
|---|---|---|---|
| transverse gate | 1 | none | 2:20 |
| transverse gate | 1 | N_{F/E}(A·), E = GF16 | 3:1 4:19 |
| transverse gate | 2 | none | 3:6 4:14 |
| transverse gate | 2 | N_{F/E}(A·), E = GF16 | 5:4 6:16 |
| transverse gate | 3 | none | 4:1 5:9 6:10 |
| transverse gate | 3 | N_{F/E}(A·), E = GF16 | 6:2 7:15 8:3 |
| transverse gate | 4 | none | 6:2 7:15 8:3 |
| transverse gate | 4 | N_{F/E}(A·), E = GF16 | 7:1 8:19 |
| inversion | 1 | none | 7:20 |
| inversion | 1 | N_{F/E}(A·), E = GF16 | 7:20 |
| inversion | 2 | none | 7:20 |
| inversion | 2 | N_{F/E}(A·), E = GF16 | 7:20 |
| inversion | 3 | none | 7:20 |
| inversion | 3 | N_{F/E}(A·), E = GF16 | 7:20 |
| inversion | 4 | none | 7:20 |
| inversion | 4 | N_{F/E}(A·), E = GF16 | 7:20 |
