# Bulk operations for rank-encoded fields (J10)

> Arrays expose ranks throughout. Matrix products and bitsliced vectors use the
> internal polynomial basis of `nimfield.md` between conversions.

> Code in `src/nimbulk.jl`, shared packing in `src/bulk.jl`, polynomial kernels
> and reduction masks in `src/polybulk.jl`. Tests in `test/nimbulk.jl`.

## Where conversion happens

Multiplication by a constant is linear over GF(2). `MulBy(c)` computes the rank
of the product of c with each rank basis bit once, then fills each byte table
by XOR. Unused high bits contribute zero. Applying the table needs no coordinate
changes. Constant broadcasts use the existing lazy broadcast machinery with a
conservative threshold of 512 elements. At that length the table beat scalar
broadcasts at degrees 3, 7, 13, 31, 63, 65 and 126. At degree 126 the margin
was smaller at 256 elements (10.30 vs 11.53 µs) than at 512 (12.49 vs 23.03 µs).
The grid measures allocating broadcasts and does not establish exact crossovers.

For a matrix product, convert each operand once, run the selected polynomial
kernel and convert each result back before adding to the destination. This costs
two input buffers and one output buffer in addition to kernel scratch space.
The size policy comes from the internal polynomial field. `ScalarMatMul` remains
the direct rank arithmetic reference.

`BitslicedVector(a)` packs the polynomial coordinates. Indexing and unpacking
convert back to ranks. Addition XORs the planes. Multiplication convolves the
planes with AND and XOR in groups of 256 elements, then reduces the high
coefficients using the same masks as polynomial matrix multiplication. The
scratch buffer holds 2n − 1 SIMD words for degree n. Completing each group
before writing it allows either input to double as the destination.

## Measurements

Julia 1.13.1, 2026-12-26. From the package directory run
`julia --project=bench bench/nimbulk.jl`. Times in microseconds for 4096 elements
or square matrices of side 64. Constant broadcasts include table construction.
Bitsliced products use packed inputs and a preallocated output. The matrix
reference writes to an existing output while the default allocates its result.

| operation | degree 13 | degree 65 |
| --- | ---: | ---: |
| scalar constant map | 11.862 | 185.840 |
| constant broadcast | 2.062 | 19.036 |
| ordinary pairwise product | 14.317 | 192.292 |
| packed pairwise product | 3.125 | 87.725 |
| scalar matrix product | 1085 | 13192 |
| default matrix product | 128.662 | 681.033 |

The packed product allocated 896 bytes and 4.10 KiB respectively. In the
degree-65 profile, 31 of 43 samples in the product included the convolution
update. The degree-13 profile was too short to interpret.
