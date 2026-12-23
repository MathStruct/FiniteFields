#implementation #characteristic-2 #algorithm

> Bulk and array operations for polynomial-basis fields `PolyElement{N, T, F}` (backlog J1a):
> multiplication by a fixed constant (`MulBy`, `ConstMulStrategy` in `c .* a`), direct carry-less
> matrix products without basis conversions (`CLMulMatMul`), and Boothby–Bradshaw bitsliced matrix
> products for arbitrary degrees $1 \le N \le 128$ (`BitslicedMatMul`, the default for large
> matrices via `BySizeMatMul`).

> Sources: T. J. Boothby, R. W. Bradshaw, "Bitslicing and the Method of Four Russians Over Larger
> Finite Fields", [arXiv:0901.1413](https://arxiv.org/abs/0901.1413) (2009) (Karatsuba polynomial
> multiplication on bit matrices over $\mathbb{F}_2$ followed by linear modular reduction);
> V. Gopal et al., *Fast CRC Computation for Generic Polynomials Using PCLMULQDQ Instruction*
> (Intel, 2009) (exact Barrett reduction of degree $\le 2N - 2$ polynomials over $\mathbb{F}_2$,
> proved in `src/polyfield.md`).
> code: `src/polybulk.jl`, sharing the generic framework of `src/bulk.jl`, `src/bitsliced_matmul.jl`
> and `src/nimber_fast.jl`.
> tests: `test/polybulk.jl`, `test/jet.jl`, `test/aqua.jl`.
> benchmarks: `bench/polybulk.jl` (`constmul`, `matmul`, `matvec`).

## Random sampling and broadcasting

`Random.rand!(rng, A::Array{P})` (`src/bulk.jl`) is already generic over `BinaryFieldElement`:
`PolyElement` is stored as a bare unsigned integer (`storage_layout(P) == true`), so bulk sampling
fills the backing storage in one call and masks to the low $N$ bits when $N < 8\,\mathrm{sizeof}(T)$.
Plain broadcasts (`a .* b`, `a .+ b`, `a .^ 3`, `inv.(a)`) compile to loops over the scalar
arithmetic, and fused in-place expressions (`out .= a .* b .+ c`) allocate zero bytes (tested in
`test/polybulk.jl`; allocating broadcasts allocate their result array).

## Multiplication by a constant: `MulBy` and `ConstMulStrategy`

For fixed $c \in \mathbb{F}_2[x]/(f)$, multiplication $x \mapsto c \cdot x$ is $\mathbb{F}_2$-linear,
so `MulBy(c)` stores byte lookup tables of size $256 \times \lceil N/8 \rceil$. Using
$B = \lceil N/8 \rceil$ columns rather than $\mathrm{sizeof}(T)$ avoids dead lookups and shrinks
the table for non-filling degrees (e.g. 9 columns / 36 KiB instead of 16 / 64 KiB at $N = 65$).

**Table construction (`mulby_tables!`):**
- For $N \le 8$: copies the $2^N$-byte row of $c$ from the compile-time product table
  `poly_mul_table(c)` and zeros the unused rows $2^N + 1 \dots 256$.
- For $N > 8$: in $\mathbb{F}_2[x]/(f)$, the unit vector $e_k = x^k$ satisfies
  $c \cdot e_{k+1} = x \cdot (c \cdot e_k) \bmod f$, so the $N$ basis images are stepped by $N$
  shifts and conditional XORs with $F = f - x^N$, and each byte column is filled in place by
  doubling ($255$ XORs per byte column) with no temporary allocations beyond `tab`.

**Defaults in `c .* a` (`default_constmul_strategy`, `mulby_threshold`):**
Unlike nimber `GF(256)` (whose `NIM256_MUL` is a global 2D matrix), `PolyElement` for $N \le 8$
already indexes a compile-time constant 1D `Vector{UInt8}` with loop-invariant `bits(c) << N`, so
`MulBy` never beat `ScalarConstMul()` across all three expressions (`new`, `into`, `fused`) at any
measured length (at Conway $2^8$, $n = 16384$, the fused expression alone was 0.290 vs 0.293
ns/element while `new` and `into` remained faster with `ScalarConstMul()`). Above $N = 96$
($13 \dots 16$ byte columns, $52 \dots 64$ KiB), table lookups lose to 8-`PCLMULQDQ` Barrett
multiplication (`CLMul`). Between those two boundaries ($9 \le N \le 96$), `LazyMulBy(P)` wins
with thresholds interpolated across degree ranges from the measured degrees below:

| degree range $N$ | byte columns $\lceil N/8 \rceil$ | `default_constmul_strategy` | `mulby_threshold` |
|---|---|---|---|
| $1 \dots 8$ | 1 | `ScalarConstMul()` | 96 (unused by default) |
| $9 \dots 13$ | 2 | `LazyMulBy(P)` | 512 |
| $14 \dots 16$ | 2 | `LazyMulBy(P)` | 256 |
| $17 \dots 32$ | 3–4 | `LazyMulBy(P)` | 64 |
| $33 \dots 48$ | 5–6 | `LazyMulBy(P)` | 128 |
| $49 \dots 56$ | 7 | `LazyMulBy(P)` | 256 |
| $57 \dots 64$ | 8 | `LazyMulBy(P)` | 384 |
| $65 \dots 80$ | 9–10 | `LazyMulBy(P)` | 256 |
| $81 \dots 96$ | 11–12 | `LazyMulBy(P)` | 512 |
| $97 \dots 128$ | 13–16 | `ScalarConstMul()` | 512 (unused by default) |

## Matrix products

`matmul!(strategy, C, A, B)`, `LinearAlgebra.mul!(C, A, B, α, β)` (for strided matrices and
vectors, with $\alpha, \beta \in \{\texttt{Bool}, P\}$) and `*` support all strategies of
`src/bulk.jl` and `src/bitsliced_matmul.jl`:

- **`ScalarMatMul(s)`** and **`TableMatMul()`**: same structure as for nimbers (`TableMatMul`
  reuses one $256 \times \lceil N/8 \rceil$ buffer).
- **`CLMulMatMul()`**: elements of `PolyElement{N, T, F}` are already in $\mathbb{F}_2[x]/(f)$,
  so no basis conversion is needed. For each entry $(i, j)$, the unreduced carry-less products
  $\sum_{k=1}^p a_{ik} b_{kj}$ have degree $\le 2N - 2$ and are accumulated by XOR in a `UInt64`
  ($N \le 32$), `UInt128` ($33 \le N \le 64$), or Karatsuba `NTuple{3, UInt128}` ($65 \le N \le 128$),
  then reduced once by exact Barrett reduction (`barrett_reduce_acc`; exactness holds for any
  polynomial of degree $\le 2N - 2$, `src/polyfield.md`).
  Without basis conversions, the column path (`clmul_columns_add!`, reading $A$ sequentially in
  storage order and allocating only one accumulator per row) beat the transposed path across all
  200 measured `matvec` shapes (by up to $14.3\times$), all 12 tall-matrix large-$q$ shapes, and
  135 of 143 square shapes (the only exception being `Conway 2^48` at $n \ge 48$, where the
  transposed path was faster by 1.2–6.6%, `0.622–0.686` vs `0.653–0.694` ns/muladd). Hence
  `clmul_by_columns(::Type{<:PolyElement}, m, p, q) = true`. Without `PCLMULQDQ`, `CLMulMatMul`
  falls back to `ScalarMatMul(default_strategy(P))`.
- **`BitslicedMatMul()`**: generalizes Boothby–Bradshaw bitsliced multiplication to every degree
  $1 \le N \le 128$. Packing (`block_planes!`, `block_from_planes!` in `src/bulk.jl`) pads $N$ up
  to the next power of two (splitting at 64 bits for $N > 64$) and reuses the register-unrolled
  delta-swap transpose `transpose_gathered`. The unreduced polynomial product over $\mathbb{F}_2[x]$
  ($2N - 1$ bit-matrix planes) is computed by recursive Karatsuba (`poly_bitsliced_matmul!`,
  splitting $n = m + h$ with $m = \lfloor n/2 \rfloor$, $h = \lceil n/2 \rceil$) calling the
  existing Four-Russians kernel `gf2_matmul_add!` at $n = 1$. The $N - 1$ high planes are then
  reduced in place modulo $f$ using compile-time remainder masks $x^{N + k - 1} \bmod f$
  (`poly_reduce_masks`).
- **`default_matmul_strategy(P)`**: `BySizeMatMul(CLMulMatMul(), BitslicedMatMul(), bitsliced_threshold(P))`,
  since `CLMulMatMul()` beat both `ScalarMatMul` and `TableMatMul` at every measured degree
  (including $N \le 8$). The threshold drops at $N = 65$ (384 → 192) because `CLMul` switches from
  one 64-bit `PCLMULQDQ` per term to three (Karatsuba), while Karatsuba bitslicing grows smoothly
  with $N$.

## Measurements

`julia --project=bench bench/polybulk.jl all` (and a boundary probe for degrees 9, 17, 40, 56,
103, 110, 119, 127 and tall-$m$ large-$q$ shapes), single run, 2026-12-23, Julia 1.13.1,
x86\_64-linux (`znver4`, 8 threads, one used, `PCLMULQDQ` available).

### Constant times array (`constmul`)

Median ns per element at $n = 16384$ (`into`: `out .= c .* a`; `fused`: `out .= c .* a .+ b`),
and the smallest measured $n$ from which `LazyMulBy(0)` (`B`) beat `ScalarConstMul()` (`C`) in
all three expressions (`new`, `into`, `fused`) at that $n$ and every larger one:

| field | $N$ | bytes | `C` into / fused | `B` into / fused | `B` wins from $n =$ |
|---|---|---|---|---|---|
| Conway $2^1$ | 1 | 1 | 0.209 / 0.290 | 0.226 / 0.290 | never |
| Conway $2^3$ | 3 | 1 | 0.209 / 0.294 | 0.226 / 0.293 | never |
| Conway $2^8$ | 8 | 1 | 0.209 / 0.293 | 0.225 / 0.290 | never |
| AES $2^8$ | 8 | 1 | 0.209 / 0.287 | 0.225 / 0.290 | never |
| Conway $2^9$ | 9 | 2 | 0.612 / — | **0.465** / — | 512 |
| Conway $2^{12}$ | 12 | 2 | 0.549 / 0.619 | **0.464 / 0.510** | 512 |
| Conway $2^{16}$ | 16 | 2 | 0.767 / 0.841 | **0.423 / 0.514** | 256 |
| Conway $2^{17}$ | 17 | 3 | 3.377 / — | **0.603** / — | 64 |
| Conway $2^{24}$ | 24 | 3 | 3.577 / 3.975 | **0.601 / 0.695** | 64 |
| Conway $2^{32}$ | 32 | 4 | 3.380 / 3.775 | **0.852 / 0.901** | 64 |
| Conway $2^{40}$ | 40 | 5 | 3.782 / — | **1.129** / — | 128 |
| Conway $2^{48}$ | 48 | 6 | 3.780 / 4.177 | **1.373 / 1.540** | 128 |
| Conway $2^{56}$ | 56 | 7 | 3.821 / — | **1.634** / — | 256 |
| Conway $2^{64}$ | 64 | 8 | 2.984 / 3.379 | **2.001 / 2.136** | 384 |
| Conway $2^{65}$ | 65 | 9 | 9.078 / 9.385 | **3.836 / 4.057** | 256 |
| Conway $2^{96}$ | 96 | 12 | 9.033 / 9.357 | **6.605 / 6.766** | 512 |
| Conway $2^{103}$ | 103 | 13 | **9.155** / — | 11.725 / — | never |
| Conway $2^{110}$ | 110 | 14 | **9.547** / — | 12.585 / — | never |
| Conway $2^{119}$ | 119 | 15 | **9.143** / — | 13.182 / — | never |
| Conway $2^{127}$ | 127 | 16 | **8.716** / — | 8.869 / — | never |
| GHASH $2^{128}$ | 128 | 16 | **7.180 / 7.906** | 8.941 / 9.307 | never |

(Rows with `—` for fused are from the boundary probe, which checked all three expressions to find
the break-even and printed `into`.)

### Matrix products (`matmul`, square $n \times n \times n$)

Minimum ns per multiply-add (`Scalar` = `ScalarMatMul(default_strategy(P))`, `Table` =
`TableMatMul()`, `CL-col` = `clmul_columns_add!`, `Bitsl` = `BitslicedMatMul()`), the smallest
measured grid size from which `Bitsl` beat `CL-col` at that size and every larger one ("measured
crossover"), and the selected `bitsliced_threshold` (conservative at degrees 32 and 128 where the
margin at the lower grid point was under 5%):

| field | $N$ | $n=64$ Scalar / Table / CL-col / Bitsl | $n=256$ CL-col / Bitsl | $n=512$ CL-col / Bitsl | measured crossover | `bitsliced_threshold` |
|---|---|---|---|---|---|---|
| Conway $2^1$ | 1 | 0.333 / 0.292 / 0.243 / **0.0362** | 0.228 / **0.00437** | 0.220 / **0.00238** | 32 | 32 |
| Conway $2^3$ | 3 | 0.559 / 0.470 / 0.401 / **0.163** | 0.381 / **0.00999** | 0.375 / **0.00518** | 48 | 48 |
| Conway $2^8$ | 8 | 0.675 / 0.608 / **0.452** / 0.609 | 0.429 / **0.0284** | 0.425 / **0.0142** | 96 | 96 |
| AES $2^8$ | 8 | 0.675 / 0.540 / **0.452** / 0.613 | 0.429 / **0.0285** | 0.425 / **0.0145** | 96 | 96 |
| Conway $2^{12}$ | 12 | 0.975 / 1.36 / **0.454** / 1.41 | 0.431 / **0.0606** | 0.427 / **0.0356** | 128 | 128 |
| Conway $2^{16}$ | 16 | 1.19 / 1.32 / **0.453** / 1.78 | 0.430 / **0.0783** | 0.427 / **0.0442** | 128 | 128 |
| Conway $2^{24}$ | 24 | 4.27 / 2.09 / **0.430** / 4.20 | 0.406 / **0.181** | 0.403 / **0.101** | 192 | 192 |
| Conway $2^{32}$ | 32 | 3.89 / 2.66 / **0.428** / 5.36 | 0.406 / **0.231** | 0.411 / **0.123** | 192 (0.404 vs 0.408) | 256 |
| Conway $2^{48}$ | 48 | 4.43 / 4.45 / **0.681** / 12.6 | 0.675 / **0.549** | 0.653 / **0.297** | 256 | 256 |
| Conway $2^{64}$ | 64 | 3.51 / 5.85 / **0.677** / 16.5 | **0.668** / 0.717 | 0.652 / **0.385** | 384 | 384 |
| Conway $2^{65}$ | 65 | 10.6 / 18.3 / **2.12** / 19.3 | 2.04 / **0.842** | 2.03 / **0.396** | 192 | 192 |
| Conway $2^{96}$ | 96 | 10.5 / 24.6 / **2.11** / 39.1 | 2.04 / **1.61** | 2.04 / **0.942** | 256 | 256 |
| GHASH $2^{128}$ | 128 | 8.84 / 33.5 / **2.09** / 48.7 | 2.04 / **1.95** | 2.03 / **1.11** | 256 (1.95 vs 2.04) | 384 |

### Matrix × vector / few columns (`matvec`)

Minimum ns per multiply-add (`tr` = `clmul_transposed_add!`, `col` = `clmul_columns_add!`),
excerpt:

| shape | Conway $2^8$ tr / col | Conway $2^{16}$ tr / col | Conway $2^{32}$ tr / col | Conway $2^{64}$ tr / col | GHASH $2^{128}$ tr / col |
|---|---|---|---|---|---|
| $256^2 \times 1$ | 1.04 / **0.434** | 1.10 / **0.434** | 1.00 / **0.409** | 2.26 / **0.658** | 5.61 / **2.04** |
| $1024^2 \times 1$ | 1.38 / **0.422** | 3.06 / **0.425** | 5.74 / **0.400** | 5.50 / **0.654** | 6.40 / **2.05** |
| $2048^2 \times 1$ | 4.55 / **0.423** | 5.75 / **0.427** | 4.95 / **0.402** | 5.84 / **0.653** | 15.3 / **2.06** |
| $2048^2 \times 16$ | 0.778 / **0.423** | 0.961 / **0.425** | 0.753 / **0.401** | 0.975 / **0.652** | 3.04 / **2.06** |
| $4096 \times 256 \times 64$ | — | — | 0.512 / **0.405** | 0.724 / **0.656** | 2.61 / **2.09** |

## What it does not do

- `BitslicedVector` remains nimber-only (`src/bulk.md`).
- Thresholds come from a single run on one CPU (`znver4`) and were not re-measured on Intel or
  CPUs without `PCLMULQDQ`, nor on rectangular shapes for `BitslicedMatMul` (the square-size rule
  `min(m, p, q) >= threshold` is shared with `src/bitsliced_matmul.md`).
- Not constant time (J6, not a goal).
