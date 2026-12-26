"""
    FiniteFieldArithmetic

Arithmetic in finite fields, characteristic 2 first. Implemented so far: the nimber fields
``\\mathbb{F}_2 \\subset \\mathbb{F}_4 \\subset \\dots \\subset \\mathbb{F}_{2^{128}}``
([`GF2`](@ref), [`GF4`](@ref), [`GF16`](@ref), [`GF256`](@ref), [`GF2_16`](@ref),
[`GF2_32`](@ref), [`GF2_64`](@ref), [`GF2_128`](@ref)), nested as integers.

Multiplication strategies ([`MulStrategy`](@ref): [`Recursive`](@ref), [`MulTable`](@ref),
[`LogTable`](@ref), [`LogTable16`](@ref), [`CLMul`](@ref)) are reached through [`mul`](@ref) and
[`inverse`](@ref); `*` uses [`default_strategy`](@ref), `inv` (and `/`)
[`default_inv_strategy`](@ref). Inversion strategies for every representation
([`InvStrategy`](@ref): [`Fermat`](@ref), [`ItohTsujii`](@ref), [`Euclid`](@ref)), direct
division (`divide`), and bulk inversion by Montgomery's trick ([`batch_inv`](@ref),
[`batch_inv!`](@ref), also behind `inv.(a)`): `src/inversion.md`.

Bulk operations (`src/bulk.md`): fast `rand!` for arrays, [`MulBy`](@ref) (multiplication by a
constant), matrix products ([`matmul!`](@ref) with a [`MatMulStrategy`](@ref), among them
[`BitslicedMatMul`](@ref) (`src/bitsliced_matmul.md`); `*` and
`LinearAlgebra.mul!` use [`default_matmul_strategy`](@ref)), [`BitslicedVector`](@ref), and the
strategies of `c .* a` ([`ConstMulStrategy`](@ref), chosen by [`default_constmul_strategy`](@ref)).

Polynomial-basis fields ``\\mathbb{F}_2[x]/(f)`` (`src/polyfield.md`, bulk operations in
`src/polybulk.md`): [`PolyElement`](@ref), the Conway fields ([`conway_field`](@ref)),
[`GF256_AES`](@ref), [`GF2_128_GHASH`](@ref), and [`embed`](@ref) between Conway fields and
between Conway and nimber fields.

The canonical fields ``\\mathbb{F}_{2^n} \\subset \\mathbf{On}_2`` for every ``n \\le 128``
(ADR-0005, `src/nimfield.md`): [`nim_field`](@ref), [`Nim`](@ref), with `Nimber` for ``n = 2^k``.

Degrees at runtime (ADR-0007, `src/dynnim.md`): [`DynNim`](@ref), one concrete type for the
elements of every ``\\mathbb{F}_{2^d} \\subset \\mathbf{On}_2``, mixed degrees computed in the field
of their lcm.

The smallest field of an element (`src/subfield.md`): [`minimal_level`](@ref),
[`minimal_degree`](@ref), [`reduce_field`](@ref).

Trace and norm, absolute and onto any subfield (`src/traceform.md`): [`field_trace`](@ref),
[`field_norm`](@ref).

The Frobenius and additive distances to subfields (`src/frobenius.md`): [`frobenius`](@ref),
[`frobenius_syndrome`](@ref), [`syndrome_weight`](@ref), [`level_distance`](@ref).

Subfield splittings ``F = E \\oplus E^\\perp`` and the transverse gate (`src/splitting.md`):
[`SubfieldSplitting`](@ref), [`split_subfield`](@ref), [`splitting_bases`](@ref),
[`transverse_coordinates`](@ref), [`transverse_weight`](@ref), [`transverse_gate`](@ref).

Algebraic normal form and degree over ``\\mathbb{F}_2``, an exhaustive diagnostic (`src/anf.md`):
[`anf!`](@ref), [`anf`](@ref), [`algebraic_degrees`](@ref), [`algebraic_degree`](@ref).

Dense univariate polynomials over a binary field, with division, `gcd` and `gcdx`
(`src/polynomial.md`): [`FieldPoly`](@ref), [`coefficients`](@ref),
[`leading_coefficient`](@ref), [`monic`](@ref).

Type stability of the arithmetic is enforced by DispatchDoctor's `@stable` (mode `"error"`); set
the preference `instability_check = "disable"` for this package to switch the checks off.
"""
module FiniteFieldArithmetic

using DispatchDoctor: @stable
using LinearAlgebra: LinearAlgebra
using Random: Random

export BinaryFieldElement, Nimber, GF2, GF4, GF16, GF256, GF2_16, GF2_32, GF2_64, GF2_128
export characteristic, degree, elements
export minimal_level, minimal_degree, reduce_field
export MulBy, BitslicedVector, batch_inv, batch_inv!
export PolyElement, poly_field, conway_field, conway_degrees, conway_generator, is_conway
export pseudo_conway_field, pseudo_conway_degrees, is_pseudo_conway
export GF256_AES, GF2_128_GHASH, embed
export Nim, nim_field
export field_trace, field_norm
export frobenius, frobenius_syndrome, syndrome_weight, level_distance
export SubfieldSplitting, split_subfield, splitting_bases, transverse_coordinates,
       transverse_weight, transverse_gate
export anf!, anf, algebraic_degrees, algebraic_degree
export FieldPoly, coefficients, leading_coefficient, monic
export DynNim, nim_degree, reduce_degree, embed_degree, is_admissible_degree, has_nim_degree, load_nim_degree!

include("binaryfield.jl")
include("nimber.jl")
include("nimber_fast.jl")
include("bulk.jl")
include("bitsliced_matmul.jl")
include("subfield.jl")
include("polyfield.jl")
include("polybulk.jl")
include("inversion.jl")
include("nimfield.jl")
include("nimbulk.jl")
include("dynnim.jl")
include("frobenius.jl")
include("traceform.jl")
include("splitting.jl")
include("anf.jl")
include("polynomial.jl")

end
