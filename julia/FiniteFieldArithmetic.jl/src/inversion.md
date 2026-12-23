#implementation #algorithm #characteristic-2

> Inversion strategies for every representation (backlog J3): `Fermat()` (square and
> multiply), `ItohTsujii()` (an addition chain whose Frobenius powers are byte tables built at
> compile time), `Euclid()` (single-loop branch-free MSB extended Euclid with 64-bit phase
> splitting for $n > 64$), direct division without a separate inverse (`divide(s, x, y)` and
> `/`), and bulk inversion by Montgomery's trick (`batch_inv`, `batch_inv!`, and `inv.(a)`).
> Defaults are chosen per representation from the measurements below.

> Sources: T. Itoh, S. Tsujii, "A fast algorithm for computing multiplicative inverses in
> GF(2^m) using normal bases", *Information and Computation* 78 (1988) 171–177; Fermat:
> $a^{q-1} = 1$ in $\mathbb{F}_q^\times$, mathlib
> [`FiniteField.pow_card_sub_one_eq_one`](https://leanprover-community.github.io/mathlib4_docs/Mathlib/FieldTheory/Finite/Basic.html#FiniteField.pow_card_sub_one_eq_one);
> P. L. Montgomery, "Speeding the Pollard and Elliptic Curve Methods of Factorization",
> *Mathematics of Computation* 48 (1987), §10.3.1 (simultaneous inversion); D. J. Bernstein,
> B.-Y. Yang, "Fast constant-time gcd computation and modular inversion", *IACR TCHES* 2019(3),
> 340–398 (branch-free `divsteps` over $\mathbb{F}_2[x]$).
> Not formalized here.
> code: `src/inversion.jl`, `Nim` specializations in `src/nimfield.jl`.
> tests: `test/inversion.jl`, `test/jet.jl`. benchmark: `bench/inversion.jl`.

## The inversion strategies

`inverse(s, a)` with `s isa InvStrategy`; `inv(a)` uses `default_inv_strategy(typeof(a))`, which
may also be a `MulStrategy` (nimbers: the norm recursion of `nimber.jl`; small polynomial bases:
`MulTable` / `LogTable` of `polyfield.jl`).

- **Fermat.** $a^{-1} = a^{2^n - 2}$, square-and-multiply with `*`: $n - 1$ squarings and
  $n - 2$ further products ($2^n - 2$ is $n - 1$ ones followed by a zero). The reference.
- **Itoh–Tsujii.** $a^{-1} = \beta_{n-1}^2$ with $\beta_k = a^{2^k - 1}$, and
  $\beta_{j+k} = \beta_j^{2^k} \beta_k$. Along the binary expansion of $n - 1$ from the top:
  $\beta_{2k} = \beta_k^{2^k}\beta_k$, and on a one bit $\beta_{2k+1} = \beta_{2k}^2\,a$. That is
  $\lfloor \log_2(n-1) \rfloor + \mathrm{popcount}(n-1) - 1$ products, and the same number of
  Frobenius powers $x \mapsto x^{2^k}$ plus a final squaring. A Frobenius power is
  $\mathbb{F}_2$-linear in *any* basis, so it is applied as byte tables (one lookup per byte of
  the storage type), built once per field type by `itoh_tsujii_plan` and spliced into an
  unrolled `@generated` method as constants. Memory: one table of $256 \times \text{sizeof}(T)$
  words per distinct $k$ in the chain (up to 384 KiB at $n = 128$).
- **Euclid (faster single-loop branch-free MSB + phase split).** The extended Euclidean algorithm
  on $(f, a)$ with $s_0 a \equiv u \pmod f$, $s_1 a \equiv v \pmod f$ and
  $\deg s_0 + \deg v \le n$, $\deg s_1 + \deg u \le n$. The first step removes $x^n$ directly
  ($u = f - a\,x^{n - \deg a}$), so $f$ never has to fit in the storage type and degree 128
  needs no wider integer. Compared to the earlier nested-loop version (which suffered ~50 %
  branch mispredictions on the inner `while d0 >= d1` exit and runtime shift-range checks), three
  changes cut Euclid's cost by 1.6–2.7×:
  1. **Single loop with branch-free conditional swap.** Each iteration compares
     `lz0 > lz1` (`leading_zeros`), swaps `(u, v)`, `(s0, s1)`, `(lz0, lz1)` with `ifelse`
     (emitting `cmov` instead of a branch), and cancels the leading bit of `u` via `k = lz1 - lz0`.
     Because `u ⊻= v << k` cancels the leading bit and on average one further bit in
     $\mathbb{F}_2[x]$, the loop averages $\approx n$ iterations with a single loop exit
     (`while u > 1`, with the irreducibility check moved outside the loop).
  2. **Native 64-bit registers and masked shifts.** For $n \le 64$, `u, v, s0, s1` run in
     `UInt64` (`euclid_msb64`) with masked shifts `x << (unsigned(k) & 63)` so LLVM omits
     out-of-range shift checks.
  3. **Three-phase `UInt128` split (`euclid_msb128`, $65 \le n \le 128$).** While
     $\min(\deg u, \deg v) \ge n - 63$ (`lz ≤ 190 - n`), the Bézout invariant guarantees
     $\deg s_0, \deg s_1 \le 63$, so Phase 1 keeps `s0, s1` in `UInt64` (and `k ≤ 62 < 64`).
     Phase 2 runs full `UInt128` while `(u | v) >= 2^64`. Once `u, v < 2^64`, Phase 3 narrows
     `u, v` to `UInt64` for native `lzcnt` and 64-bit shifts while `s0, s1` remain `UInt128`.
     Every phase exits cleanly if `u ≤ 1` (e.g. when `u == 1` immediately after step 0).
  Uses zero compile-time tables and needs no `PCLMULQDQ`. For nimbers from GF(2^16) up it runs
  in the polynomial basis of `CLMul` (below that as `MulTable`); for `Nim` in its internal
  polynomial basis.

## Direct division: `divide(s, x, y)` and `/`

`divide(s, x, y)` computes $x / y$ under strategy `s`, defaulting to `x * inverse(s, y)`, with
direct implementations that avoid a separate inverse:

- **`divide(LogTable(), a, b)`** (`PolyElement`, $n \le 16$): one lookup
  `ex[q + lg[a] - lg[b] + 1]` in the $2q$-entry antilog table ($q = 2^n - 1$).
- **`divide(Euclid(), x, y)`** (Euclid started at $s_1 = x$):
  - For $n \le 64$ (`euclid_msb_div_unred`): runs the same single-loop branch-free MSB Euclid
    with $s_1 = x$ unreduced in `UInt64` ($n \le 32$, since $\deg s_0 \le 2n - 2 \le 62$) or
    `UInt128` ($33 \le n \le 64$, $\deg s_0 \le 126$), then reduces `s0` once modulo $f$ by
    exact Barrett reduction (`barrett_reduce_acc`, or shift-XOR `poly_rem_bits` when
    `!has_pclmul()`). For nimbers of degree 16–64, reduces modulo the sparse `poly_modulus`.
  - For $65 \le n \le 128$ (`euclid_divsteps_bits`): branch-free LSB Bernstein–Yang `divsteps`
    in `UInt128` (no wider integer). After stripping $t = \mathrm{trailing\_zeros}(y)$ and
    dividing $x$ by $x^t \bmod f$, step 1 swaps $f = y_0$ and $g = (f_{\text{mod}} + y_0)/x$
    (both $< 2^n$) with $\delta = -t$; each of the $2n - 2 - t$ branch-free steps updates
    $(f, g, s_0, s_1)$ while dividing $s_1$ by $x \bmod f$ via
    `(s >> 1) ⊻ (-T(s & 1) & f_div_x)` where `f_div_x = (low >> 1) | (1 << (n - 1))`.
    Invariant: $s_0 y_0 \equiv a_{\text{adj}} f \pmod{f_{\text{mod}}}$ and $d_f + d_g$ drops by
    1 per step from $2n - 2 - t$ to $0$, leaving $f = 1$ and $s_0 = x / y \bmod f_{\text{mod}}$.
- **Default `/` (`Base.:/`):** on `PolyElement`, uses `MulTable` for $n \le 8$, direct
  `LogTable` division for $9 \le n \le 16$, direct `Euclid` division for $17 \le n \le 32$ (where
  $s_0, s_1$ stay in a single `UInt64` and avoid the final carry-less product), and `x * inv(y)`
  above $n = 32$ (where single-width fast `Euclid` + one 2.5–8.4 ns `CLMul` product beats wider
  or per-step-reduced direct Euclid). On `Nim`, computes `from_nimpoly(to_nimpoly(a) / to_nimpoly(b))`,
  eliminating two basis conversions compared to `a * inv(b)`. Nimbers keep `x * inv(y)`.

## Bulk inversion: Montgomery's trick (`batch_inv`, `batch_inv!`, `inv.(a)`)

For $k$ nonzero elements $a_1, \dots, a_k \in F^\times$, Montgomery's trick computes prefix
products $p_i = a_1 \cdots a_i$ ($k - 1$ products), one scalar inverse $u = p_k^{-1}$, and a
backward sweep $a_i^{-1} = p_{i-1} u$, $u \leftarrow u a_i$ ($2(k - 1)$ products): total
$3(k - 1)$ products and 1 inverse instead of $k$ inverses.

- **Four-lane cache-blocked kernel (`MONT_BLOCK = 256`).** A single prefix chain
  `p[i] = p[i-1] * src[i]` is latency-bound (one product latency per element on both sweeps).
  Interleaving four independent prefix lanes in lockstep within 256-element L1-resident blocks,
  combining the four lane products with 3 products and 1 inverse, lets the CPU's out-of-order
  execution overlap the multiplication latencies (cutting `Conway 64` from 12.4 to 9.2 ns/elem
  and `GHASH 128` from 40.2 to 23.4 ns/elem). Out-of-place `PolyElement` `batch_inv!(dst, src)`
  stores prefix products in `dst` with zero temporary allocations; in-place `batch_inv!(a)` uses
  one block buffer of at most 256 elements; overlapping views (`Base.mightalias`) copy `src`
  once; non-`IndexLinear` arrays (`Transpose`, strided views) gather/scatter in 256-element chunks.
- **Polynomial-basis Montgomery for `GF2_64`, `GF2_128`, and `Nim`.** In `GF2_64` and `GF2_128`
  nimbers, three full nimber products cost more than one norm-recursion inverse (57 vs 43 ns at
  `GF2_64`, 119 vs 110 ns at `GF2_128`) because each product pays two basis conversions.
  Converting each element once (`to_poly` into the 256-element block buffer), running the 4-lane
  Montgomery sweeps with `poly_mulmod` (when `has_pclmul()`), and converting results back once
  (`from_poly`) drops `GF2_64` to 9.8 ns (4.45×) and `GF2_128` to 31.0 ns (3.55×). `Nim` does
  the same in its internal polynomial basis (`to_nimpoly` / `from_nimpoly`).
- **Strategies and `inv.(a)` hook.** `BulkInvStrategy` has `ScalarInv()` and
  `MontgomeryInv(threshold)`. `default_bulkinv_strategy(F)` selects `ScalarInv()` for nimbers up
  to `GF2_32` and for `PolyElement`/`Nim` of degree $\le 16$ (where `inv` is a table lookup or
  cheaper than three products), and `MontgomeryInv(F)` elsewhere (threshold 2 for `PolyElement`,
  4 for `GF2_64`, `GF2_128`, `Nim`). Standalone `inv.(a)` and `dst .= inv.(a)` hook into
  `batch_inv` / `batch_inv!` via `BulkInvStyle{S}` (only when `default_bulkinv_strategy(F)` is
  `MontgomeryInv`, so `ScalarInv` fields have zero overhead); fused broadcasts such as
  `out .= a .+ inv.(b)` and `out .= c .* a .+ inv.(b)` unwrap `BulkInvStyle` and stay fused
  with zero allocations.

## Tests

`test/inversion.jl`: every `InvStrategy` on all 8 nimber levels against `Recursive` (all of
`GF2_16`, random + corner elements elsewhere), on 21 polynomial-basis fields (Conway degrees
1–127, `poly_field(1, 0x00)`, AES, GHASH, `pseudo_conway_field(128)`), and on 6 `Nim` fields;
BigInt Fermat oracle on up to 60 nonzero elements per polynomial-basis field; adversarial Euclid inputs (powers of $x$,
`(f ⊻ 1) >> 1` exercising the `UInt128` phase-exit boundary, degree 62–65 boundaries) and
reducible moduli throwing `ArgumentError`; `divide(s, x, y)` and `/` (including exhaustive
`conway_field(8)` and `GF256_AES` direct Euclid and `LogTable` division, and `0 / 0` throwing
`DivideError`); `batch_inv`, `batch_inv!`, and `inv.(a)` across 25 fields and 20 lengths
(0–513), zero-element `DivideError` checks at sampled positions including around the 256-element
block boundary (indices 1, 255, 256, 257, 270, 300), `DimensionMismatch`, forward/backward/reversed
overlapping views and repeated-index in-place views under `ScalarInv`, `MontgomeryInv` (both
below and above threshold), default dispatch and `.= inv.(...)`, abstract/union element arrays, 0-dimensional arrays, 0-based
offset-indexed arrays, strided views, 2D matrices, `transpose`, broadcast shape expansion, fused
broadcasts (including `ConstMulStyle` + `BulkInvStyle` and zero-allocation checks), and
`PCLMUL[] = false` software fallback. JET `@test_opt` covers `inverse`, `divide`, `inv`, `/`,
`batch_inv`, `batch_inv!`, and standalone/fused `inv.` broadcasts across 13 representative
nimber, polynomial-basis and `Nim` fields in `test/jet.jl`.

## Measurements

`bench/inversion.jl`, one run, Julia 1.13.1, x86_64-linux (CPU reported as `znver4`,
`PCLMULQDQ` available), 2026-12-23. Throughput over $L = 4096$ random nonzero elements; latency
is a chain `x = inverse(s, x) + y`.

### Scalar inversion (ns per inverse, throughput / latency)

| field | default | Fermat | ItohTsujii | Euclid |
|---|---|---|---|---|
| nimber GF(2^8) | MulTable 0.3 / 1.3 | 9.2 / 20.4 | 2.8 / 11.5 | 0.4 / 1.1 (= MulTable) |
| nimber GF(2^16) | LogTable16 0.7 / 6.1 | 69.0 / 75.0 | 19.0 / 34.0 | 23.3 / 26.5 |
| nimber GF(2^32) | LogTable16 6.0 / 25.3 | 416.3 / 409.6 | 84.3 / 87.5 | 47.6 / 50.4 |
| nimber GF(2^64) | MulTable 43.4 / 44.7 | 2346.1 / 2314.1 | 240.9 / 244.8 | 105.2 / 104.7 |
| nimber GF(2^128) | CLMul 109.8 / 113.3 | 9129.2 / 9134.5 | 674.5 / 674.2 | 315.7 / 320.1 |
| Conway GF(2^8) | MulTable 0.4 / 1.2 | 17.1 / 22.8 | 1.9 / 12.3 | 7.3 / 10.0 |
| AES GF(2^8) | MulTable 0.4 / 1.2 | 17.2 / 22.7 | 1.9 / 11.8 | 7.2 / 10.0 |
| Conway GF(2^16) | LogTable 0.7 / 6.3 | 95.1 / 123.5 | 25.1 / 55.6 | 18.8 / 21.8 |
| Conway GF(2^17) | **Euclid 20.3 / 23.3** | 187.7 / 190.5 | 33.0 / 46.2 | 20.3 / 23.3 |
| Conway GF(2^24) | **Euclid 31.9 / 35.4** | 269.3 / 270.4 | 66.0 / 79.1 | 32.1 / 35.3 |
| Conway GF(2^32) | **Euclid 46.2 / 48.0** | 350.9 / 354.0 | 73.7 / 88.1 | 46.1 / 48.0 |
| Conway GF(2^33) | **Euclid 49.6 / 50.1** | 369.5 / 369.3 | 57.9 / 69.2 | 49.6 / 49.8 |
| Conway GF(2^48) | **Euclid 72.1 / 72.4** | 535.4 / 537.9 | 111.5 / 123.0 | 72.0 / 72.4 |
| Conway GF(2^63) | **Euclid 94.4 / 94.7** | 689.0 / 688.3 | 110.8 / 124.3 | 94.4 / 94.7 |
| Conway GF(2^64) | Euclid 96.0 / **96.4** | 502.6 / 501.1 | **94.0** / 107.4 | 96.0 / 96.4 |
| Conway GF(2^65) | **Euclid 122.9 / 123.1** | 1808.2 / 1809.3 | 194.8 / 202.1 | 122.9 / 123.2 |
| Conway GF(2^80) | **Euclid 164.2 / 164.8** | 2161.5 / 2163.1 | 299.0 / 304.5 | 164.2 / 164.8 |
| Conway GF(2^96) | **Euclid 205.0 / 205.1** | 2623.7 / 2566.6 | 316.3 / 321.2 | 205.0 / 205.1 |
| Conway GF(2^127) | **Euclid 282.0 / 281.6** | 3526.1 / 3510.4 | 329.2 / 334.2 | 281.9 / 281.7 |
| GHASH GF(2^128) | **Euclid 289.5 / 289.1** | 2935.3 / 2940.5 | 326.0 / 332.6 | 289.5 / 289.1 |
| Nim GF(2^12) | 2.7 / 7.4 (LogTable) | 94.9 / 95.9 | 33.1 / 48.1 | 17.6 / 20.3 |
| Nim GF(2^30) | 44.9 / 46.9 (Euclid) | 515.5 / 514.8 | 95.9 / 106.7 | 44.7 / 47.0 |
| Nim GF(2^60) | 98.2 / 97.7 (Euclid) | 2149.6 / 2145.6 | 272.7 / 278.3 | 98.0 / 97.7 |
| Nim GF(2^127) | 311.2 / 313.2 (Euclid) | 11600.0 / 11603.6 | 730.7 / 732.8 | 310.8 / 315.0 |

Reading and decision for scalar `inv`:
- **Polynomial bases above degree 16: `Euclid()` replaces `ItohTsujii()` as `default_inv_strategy`.**
  On `znver4`, the single-loop branch-free MSB Euclid (with 3-phase `UInt128` splitting) beats
  `ItohTsujii()` on 11 of 12 measured degrees above 16 by 1.13–2.06× in throughput and 1.15–2.24×
  in latency, ties within 2.1 % on throughput at degree 64 while still winning latency (96.4 vs
  107.4 ns), needs zero table memory (against up to 384 KiB for `ItohTsujii`), and does not rely
  on `PCLMULQDQ`. Degrees $\le 8$ keep `MulTable()`, 9–16 keep `LogTable()`.
- **Nimbers: defaults unchanged.** Norm recursion still beats all three strategies at every
  level; `Euclid` now beats `ItohTsujii` by 1.8–2.3× on `GF2_32`–`GF2_128`.
- **Other Euclid variants tested before settling (`scratch/bench_j3_proto*.jl`):** a 2-bit
  quotient step in MSB Euclid was slower than 1-bit cmov at every degree (e.g. 177 vs 117 ns at
  degree 64) because the extra conditional shift sits on the critical path; standalone LSB
  `divsteps` ran $\approx 2n$ iterations (199 ns at 64, 573 ns at 128); batched 31/62-step
  `divsteps` with `clmul64` Montgomery reduction measured 246 ns at 64 and 522–537 ns at
  127–128 (slower than `euclid_msb128`'s 282–290 ns).

### Direct division `x / y` (ns per division, throughput over $L = 4096$)

| field | default `/` | `x * inv(y)` | `x * inverse(Euclid(), y)` | `divide(Euclid(), x, y)` | `divide(LogTable(), x, y)` |
|---|---|---|---|---|---|
| nimber GF(2^64) | 63.3 | 63.2 | 127.8 | 137.9 | – |
| nimber GF(2^128) | 150.4 | 150.2 | 349.3 | 611.4 | – |
| Conway GF(2^8) | 0.7 | 0.7 | 8.0 | 8.8 | 0.7 |
| Conway GF(2^16) | **1.1** | 2.1 | 19.6 | 20.3 | 1.2 |
| Conway GF(2^17) | **21.6** | 23.6 | 23.6 | 21.6 | – |
| Conway GF(2^32) | **47.3** | 50.5 | 50.9 | 49.2 | – |
| Conway GF(2^33) | 53.3 | 53.0 | 52.7 | 55.5 | – |
| Conway GF(2^64) | 100.6 | 100.3 | 100.5 | 116.6 | – |
| Conway GF(2^65) | 133.3 | 133.1 | 132.6 | 293.6 | – |
| Conway GF(2^127) | 292.3 | 291.4 | 292.0 | 586.1 | – |
| GHASH GF(2^128) | 297.5 | 297.2 | 297.2 | 584.9 | – |
| Nim GF(2^12) | **3.2** | 5.7 | 19.5 | 18.3 | – |
| Nim GF(2^30) | **46.8** | 51.5 | 51.6 | 46.6 | – |
| Nim GF(2^60) | **107.4** | 113.3 | 113.2 | 122.2 | – |
| Nim GF(2^127) | **329.4** | 355.5 | 355.4 | 598.1 | – |

Reading: direct `LogTable` division cuts Conway GF(2^16) division nearly in half (1.1 vs 2.1 ns).
Direct unreduced MSB Euclid beats `x * inv(y)` for $17 \le n \le 32$ (21.6 vs 23.6 ns at 17, 47.3
vs 50.5 ns at 32) because `s0, s1` still fit in `UInt64`; above degree 32, widening `s0, s1` to
`UInt128` ($33 \le n \le 64$) or reducing per step in LSB `divsteps` ($n \ge 65$) costs more than
a single 2.5–8.4 ns `CLMul` product, so `/` uses `x * inv(y)`. On `Nim`, dividing inside the
internal polynomial basis saves two basis conversions at every degree.

### Bulk inversion: Montgomery's trick (ns per element over $L = 4096$)

| field | default | `ScalarInv` | `MontgomeryInv` (oop) | `MontgomeryInv` (inp) | `inv.(a)` | speedup |
|---|---|---|---|---|---|---|
| nimber GF(2^8) | `ScalarInv` | 0.4 | 1.3 | 1.3 | 0.4 | 1.00× |
| nimber GF(2^16) | `ScalarInv` | 0.7 | 4.7 | 4.8 | 0.7 | 1.00× |
| nimber GF(2^32) | `ScalarInv` | 5.7 | 20.1 | 19.1 | 6.0 | 0.95× |
| nimber GF(2^64) | `MontgomeryInv` | 43.6 | **9.8** | 9.8 | 9.8 | **4.45×** |
| nimber GF(2^128) | `MontgomeryInv` | 110.2 | **31.4** | 30.8 | 31.0 | **3.55×** |
| Conway GF(2^8) | `ScalarInv` | 0.3 | 1.4 | 1.4 | 0.3 | 1.00× |
| Conway GF(2^16) | `ScalarInv` | 0.7 | 3.8 | 3.8 | 0.7 | 1.00× |
| Conway GF(2^17) | `MontgomeryInv` | 20.4 | **10.0** | 10.1 | 10.0 | **2.04×** |
| Conway GF(2^32) | `MontgomeryInv` | 46.3 | **10.0** | 10.1 | 10.0 | **4.63×** |
| Conway GF(2^64) | `MontgomeryInv` | 96.0 | **9.2** | 9.2 | 9.2 | **10.43×** |
| Conway GF(2^65) | `MontgomeryInv` | 124.0 | **28.0** | 27.7 | 27.7 | **4.48×** |
| Conway GF(2^127) | `MontgomeryInv` | 282.9 | **27.4** | 27.2 | 27.4 | **10.32×** |
| GHASH GF(2^128) | `MontgomeryInv` | 291.2 | **23.4** | 24.6 | 23.4 | **12.44×** |
| Nim GF(2^12) | `ScalarInv` | 2.4 | 2.5 | 2.5 | 2.4 | 1.00× |
| Nim GF(2^17) | `MontgomeryInv` | 24.9 | **12.2** | 12.2 | 12.2 | **2.04×** |
| Nim GF(2^30) | `MontgomeryInv` | 45.0 | **12.2** | 12.2 | 12.3 | **3.66×** |
| Nim GF(2^60) | `MontgomeryInv` | 98.3 | **16.3** | 16.3 | 16.3 | **6.03×** |
| Nim GF(2^127) | `MontgomeryInv` | 311.4 | **50.6** | 50.7 | 50.7 | **6.14×** |

Break-even by array length $k$ (total ns, `ScalarInv` / `MontgomeryInv(1)`):

| field | $k = 2$ | $k = 3$ | $k = 4$ | $k = 6$ | $k = 8$ | $k = 12$ | $k = 16$ | $k = 32$ |
|---|---|---|---|---|---|---|---|---|
| `GF2_64` | 80 / 80 | 120 / 90 | 150 / 100 | 220 / 130 | 300 / 140 | 480 / 180 | 681 / 210 | 1362 / 380 |
| `GF2_128` | 190 / 180 | 290 / 220 | 411 / 260 | 641 / 330 | 881 / 370 | 1322 / 500 | 1754 / 631 | 3536 / 1132 |
| Conway 17 | 50 / 50 | 70 / 70 | 90 / 90 | 130 / 130 | 180 / 130 | 250 / 160 | 320 / 200 | 651 / 370 |
| Conway 32 | 100 / 70 | 130 / 100 | 180 / 130 | 280 / 150 | 360 / 140 | 541 / 200 | 711 / 230 | 1352 / 370 |
| Conway 64 | 200 / 110 | 270 / 140 | 360 / 150 | 490 / 160 | 771 / 190 | 1102 / 220 | 1462 / 250 | 2975 / 370 |
| Conway 65 | 260 / 170 | 370 / 230 | 490 / 250 | 681 / 360 | 991 / 330 | 1432 / 450 | 1903 / 571 | 3847 / 971 |
| GHASH 128 | 551 / 310 | 861 / 380 | 1092 / 400 | 1693 / 500 | 2254 / 470 | 3286 / 531 | 4418 / 621 | 8786 / 961 |
| Nim 17 | 70 / 70 | 80 / 80 | 100 / 100 | 160 / 150 | 210 / 150 | 330 / 200 | 400 / 240 | 801 / 440 |
| Nim 60 | 200 / 130 | 270 / 150 | 360 / 180 | 591 / 210 | 711 / 220 | 1102 / 290 | 1502 / 350 | 2875 / 602 |
| Nim 127 | 611 / 350 | 951 / 431 | 1162 / 491 | 1803 / 611 | 2424 / 631 | 3616 / 841 | 4738 / 1031 | 9437 / 1823 |

Montgomery never loses at $k \ge 2$ on any field where `default_bulkinv_strategy` selects it,
reaching 2.0–12.4× speedup at $L = 4096$.
