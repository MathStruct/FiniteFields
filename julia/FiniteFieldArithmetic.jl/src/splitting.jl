# J14: subfield splittings F = E ⊕ E⊥ and the transverse gate. Theory, the choice of the
# complement and measurements: splitting.md beside this file.

"""
    SubfieldSplitting(F, d; kind = :auto)

A direct-sum decomposition ``F = E \\oplus E^\\perp`` of ``F = \\mathbb{F}_{2^n}`` (the type `F`)
as an ``\\mathbb{F}_2``-vector space, where ``E = \\mathbb{F}_{2^d}``, ``d \\mid n``, is the
subfield ``\\{x : x^{2^d} = x\\}`` (the kernel of [`frobenius_syndrome`](@ref)). The subfield is
unique as a set, so the splitting depends only on `F`, `d` and the complement:

- `kind = :trace`: ``E^\\perp = \\ker \\mathrm{Tr}_{F/E}``. A complement exactly when ``n/d`` is
  odd (then ``\\mathrm{Tr}_{F/E}(e) = (n/d)\\,e = e`` on ``E``); canonical, and
  ``x_E = \\mathrm{Tr}_{F/E}(x)``.
- `kind = :coordinate`: ``E^\\perp`` is spanned by the unit vectors of the storage bits that are
  not pivots of the reduced echelon form of ``E`` (pivot: the highest set bit). It depends on the
  representation of `F`, so it is not canonical; for the nimbers it is the upper bits,
  ``E^\\perp = \\{x : x < 2^n,\\ x \\bmod 2^d = 0\\}``.
- `kind = :auto` (the default): `:trace` if ``n/d`` is odd, else `:coordinate`.

Building one allocates and costs 1–150 µs (more for larger `n`; `splitting.md`); keep it and apply it with
[`split_subfield`](@ref), [`transverse_coordinates`](@ref), [`transverse_weight`](@ref) and
[`transverse_gate`](@ref), which are table lookups. The bases: [`splitting_bases`](@ref).

```jldoctest
julia> S = SubfieldSplitting(GF256, 4)
SubfieldSplitting(GF(2^8) = GF(2^4) ⊕ E⊥, coordinate complement)

julia> split_subfield(S, GF256(0x53))
(0x03, 0x50)
```
"""
struct SubfieldSplitting{F <: BinaryFieldElement, T <: Unsigned}
    d::Int
    kind::Symbol
    subfield::Vector{F}        # reduced echelon basis of E, by increasing pivot
    transverse::Vector{F}      # basis b_1, …, b_{n-d} of E⊥, by increasing pivot
    coord::Matrix{T}           # byte tables of x ↦ the coordinates of x_⊥ in (b_i)
    lift::Matrix{T}            # byte tables of c ↦ Σ c_i b_i
    mask::T                    # the n - d low bits
end

function Base.show(io::IO, S::SubfieldSplitting{F}) where {F}
    print(io, "SubfieldSplitting(GF(2^", degree(F), ") = GF(2^", S.d, ") ⊕ E⊥, ",
          S.kind === :trace ? "trace kernel" : "coordinate complement", ")")
end

"""
    splitting_bases(S::SubfieldSplitting{F}) -> (Vector{F}, Vector{F})

The ``\\mathbb{F}_2``-bases of ``E`` and ``E^\\perp``, together a basis of `F`: the reduced
echelon form of ``E`` and the basis ``b_1, \\dots, b_{n-d}`` of ``E^\\perp`` in which
[`transverse_coordinates`](@ref) are taken (unit vectors for `:coordinate`, the reduced echelon
form of ``\\ker \\mathrm{Tr}_{F/E}`` for `:trace`), both by increasing pivot.
"""
splitting_bases(S::SubfieldSplitting) = (copy(S.subfield), copy(S.transverse))

"""
    split_subfield(S::SubfieldSplitting, x) -> (x_E, x_⊥)

The components of `x` in ``F = E \\oplus E^\\perp``: ``x = x_E + x_\\perp`` with ``x_E \\in E``,
``x_\\perp \\in E^\\perp``, both of the type of `x`. ``\\mathbb{F}_2``-linear.
"""
function split_subfield end

"""
    transverse_coordinates(S::SubfieldSplitting, x) -> Unsigned

The coordinates ``c`` of ``x_\\perp`` in the basis ``b_1, \\dots, b_{n-d}`` of ``E^\\perp``
([`splitting_bases`](@ref)), bit ``i - 1`` of the result for ``b_i``. For `:coordinate` these are
the bits of `x` outside the pivots of ``E``, packed.
"""
function transverse_coordinates end

"""
    transverse_weight(S::SubfieldSplitting, x) -> Int

The Hamming weight of [`transverse_coordinates`](@ref)`(S, x)`: zero exactly on ``E``, constant
on cosets of ``E``, subadditive. For `:coordinate` it is the Hamming weight of the bits of
``x_\\perp``; for `:trace` it is at most that.
"""
function transverse_weight end

"""
    transverse_gate(S::SubfieldSplitting, x)
    transverse_gate(S::SubfieldSplitting, x, g)

The transverse gate ``\\sigma_{\\text{trans}}(x_E + x_\\perp) = x_E + \\tilde\\sigma(x_\\perp)``:
it keeps the ``E``-component and maps the transverse coordinates ``c`` by `g` (the result masked
to ``n - d`` bits). The default ``\\tilde\\sigma(c)_i = c_i c_{i+1}`` (``c_{n-d+1} = 0``), i.e.
`c & (c >> 1)`, is quadratic over ``\\mathbb{F}_2`` and contracts the
[`transverse_weight`](@ref) by at least one on ``F \\setminus E``, so ``\\sigma_{\\text{trans}}``
fixes ``E`` pointwise and reaches it after ``w`` steps from weight ``w``. It is not injective:
no weight-contracting map is. This choice of ``\\tilde\\sigma`` is ours, not canonical
(`splitting.md`).

```jldoctest
julia> S = SubfieldSplitting(GF256, 4);

julia> transverse_gate(S, GF256(0x73))     # transverse bits 0111 ↦ 0011
0x33
```
"""
function transverse_gate end

# --- Construction (cold) ------------------------------------------------------------------------

sp_topbit(r::UInt128) = 127 - leading_zeros(r)

# Reduced row echelon form, pivot = highest set bit, sorted by increasing pivot.
function rref_top(vs)
    rows = UInt128[]
    for v in vs
        r = UInt128(v)
        for q in rows
            isodd(r >> sp_topbit(q)) && (r ⊻= q)
        end
        iszero(r) && continue
        p = sp_topbit(r)
        rows = UInt128[isodd(q >> p) ? q ⊻ r : q for q in rows]
        push!(rows, r)
    end
    return sort!(rows; by = sp_topbit)
end

# The kernel of the F_2-linear map with images img[i] of the unit vectors e_{i-1} (n of them).
function kernel_basis(img::Vector{UInt128})
    rows = Tuple{UInt128, UInt128}[]             # (image, preimage), images in echelon form
    ker = UInt128[]
    for (i, v) in enumerate(img)
        r, c = v, UInt128(1) << (i - 1)
        for (q, qc) in rows
            isodd(r >> sp_topbit(q)) && (r ⊻= q; c ⊻= qc)
        end
        iszero(r) ? push!(ker, c) : push!(rows, (r, c))
    end
    return ker
end

# The inverse of the invertible n × n matrix over F_2 with columns `cols`: its columns, i.e. the
# coordinates of the unit vectors e_0, …, e_{n-1} in the basis `cols`.
function coordinates_of_units(cols::Vector{UInt128}, n::Int)
    # Gauss–Jordan on the rows (bit j of row r = bit r of cols[j + 1]), augmented by I
    a = [foldl((acc, j) -> acc | (UInt128((cols[j + 1] >> r) & 1) << j), 0:(n - 1); init = UInt128(0))
         for r in 0:(n - 1)]
    b = [UInt128(1) << r for r in 0:(n - 1)]
    for col in 0:(n - 1)
        p = findfirst(r -> isodd(a[r] >> col), (col + 1):n)
        p === nothing && error("not a basis")
        p += col
        a[col + 1], a[p] = a[p], a[col + 1]
        b[col + 1], b[p] = b[p], b[col + 1]
        for r in 1:n
            r != col + 1 && isodd(a[r] >> col) && (a[r] ⊻= a[col + 1]; b[r] ⊻= b[col + 1])
        end
    end
    # row j of the inverse is b[j + 1]; column i: bit i of each row
    return [foldl((acc, j) -> acc | (UInt128((b[j + 1] >> i) & 1) << j), 0:(n - 1); init = UInt128(0))
            for i in 0:(n - 1)]
end

function SubfieldSplitting(::Type{F}, d::Integer; kind::Symbol = :auto) where {F <: BinaryFieldElement}
    n = degree(F)
    T = storagetype(F)
    (d >= 1 && n % d == 0) ||
        throw(ArgumentError("GF(2^$d) is not a subfield of GF(2^$n): need 1 ≤ d and d | n"))
    d = Int(d)
    k = n ÷ d
    kind === :auto && (kind = isodd(k) ? :trace : :coordinate)
    kind in (:trace, :coordinate) ||
        throw(ArgumentError("kind must be :auto, :trace or :coordinate, not :$kind"))
    kind === :trace && iseven(k) &&
        throw(ArgumentError("ker Tr_{F/E} contains E when n/d = $k is even: no complement; use kind = :coordinate"))
    unit(i) = unsafe_frombits(F, one(T) << i)
    E = rref_top(kernel_basis([UInt128(bits(frobenius_syndrome(unit(i), d))) for i in 0:(n - 1)]))
    length(E) == d || error("the subfield GF(2^$d) of $F has dimension $(length(E))")
    if kind === :trace
        tr(x) = sum(frobenius(x, d * i) for i in 0:(k - 1))
        P = rref_top(kernel_basis([UInt128(bits(tr(unit(i)))) for i in 0:(n - 1)]))
    else
        piv = Set(sp_topbit(r) for r in E)
        P = UInt128[UInt128(1) << i for i in 0:(n - 1) if !(i in piv)]
    end
    length(P) == n - d || error("the complement of GF(2^$d) in $F has dimension $(length(P))")
    # coordinates of e_i in the basis (E…, P…); the transverse ones are the last n - d
    cu = coordinates_of_units(UInt128[E; P], n)
    W = 8 * sizeof(T)
    coord_img = zeros(T, W)
    for i in 1:n
        coord_img[i] = (cu[i] >> d) % T
    end
    lift_img = zeros(T, W)
    for i in 1:(n - d)
        lift_img[i] = P[i] % T
    end
    mask = n - d == W ? typemax(T) : (one(T) << (n - d)) - one(T)
    return SubfieldSplitting{F, T}(d, kind, [unsafe_frombits(F, r % T) for r in E],
                                   [unsafe_frombits(F, r % T) for r in P],
                                   byte_tables(coord_img), byte_tables(lift_img), mask)
end

# --- Application (hot) ----------------------------------------------------------------------------

@stable default_mode = "error" begin
    transverse_coordinates(S::SubfieldSplitting{F, T}, x::F) where {F, T} = apply_bytes(S.coord, bits(x))

    transverse_weight(S::SubfieldSplitting{F, T}, x::F) where {F, T} =
        count_ones(transverse_coordinates(S, x))

    function split_subfield(S::SubfieldSplitting{F, T}, x::F) where {F, T}
        p = apply_bytes(S.lift, transverse_coordinates(S, x))
        return (unsafe_frombits(F, bits(x) ⊻ p), unsafe_frombits(F, p))
    end

    transverse_gate(S::SubfieldSplitting{F, T}, x::F) where {F, T} =
        transverse_gate(S, x, c -> c & (c >> 1))

    # x_E + Σ g(c)_i b_i = x + Σ (c ⊻ g(c))_i b_i, by linearity of the lift
    function transverse_gate(S::SubfieldSplitting{F, T}, x::F, g::G) where {F, T, G}
        c = transverse_coordinates(S, x)
        gc = convert(T, g(c))::T & S.mask
        return unsafe_frombits(F, bits(x) ⊻ apply_bytes(S.lift, c ⊻ gc))
    end
end
