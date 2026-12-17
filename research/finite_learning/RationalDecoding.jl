# The R9 learners ("Learning as decoding", "Rational decoding (R9)"): one-variable rational maps
# y = P(x)/Q(x) with P, Q ∈ GF(2^d)[X] (deg P ≤ r1, deg Q ≤ r2), x, y ∈ GF(2^n), d | n.
#   cleared_solve       the cleared-denominator system y_i Q(x_i) + P(x_i) = 0, homogeneous; the
#                       scaling is fixed by setting the top coefficient q_J of Q to 1 for
#                       J = R2, R2 - 1, …, 0 (the first consistent J); every coefficient over the
#                       basis of GF(2^d) (`subfield_basis`), each equation expanded into n
#                       equations over GF(2) and solved with `bit_solve`, as `subfield_solve` does
#   canonical           P/Q with gcd(P, Q) = 1 and Q monic (J16's `gcd`, `monic`)
#   orbit_mass          the number of points of the GF(2^d)-Frobenius orbits of the samples: a
#                       polynomial over GF(2^d) vanishing on the samples vanishes on their orbits
#   rational_solve      d known; pole handling :none, :clear (solve for (P Q, Q²), which satisfies
#                       the equation at poles too) or :ransac (minimal subsets of samples)
#   rational_srm_solve  structural risk minimization over the divisor lattice, d ascending
#
# The pole model: σ(0) = 0 gives a target a value at a pole x0 (Q(x0) = 0) that the cleared
# equation does not see (it reads P(x0) = 0, false for coprime P, Q). A hypothesis is
# *consistent* with the data if every sample has y Q(x) = P(x) or Q(x) = 0 (`consistent`). The
# *strict* model (poles = :none) asks y Q(x) = P(x) everywhere.
#
# Certificates (proved in the note):
#   strict:  orbit_mass(xs, d)              > r1 + r2   ⇒ no other strictly consistent
#            hypothesis of the class has a different reduced form;
#   poles:   orbit_mass(xs[Q(x) ≠ 0], d)    > r1 + 2r2  ⇒ the same for the pole model.
module RationalDecoding

using FiniteFieldArithmetic, Random
using FiniteFieldArithmetic: bits
using ..FiniteLearning: bit_solve
using ..SubfieldLattice: subfield_basis, divisors_of

export rational_eval, canonical, consistent, strictly_consistent, orbit_mass, cleared_solve,
       rational_solve, rational_srm_solve, random_rational, mobius, ransac_size

"P(x)/Q(x), and 0 at a pole (σ(0) = 0)."
function rational_eval(P::FieldPoly{F}, Q::FieldPoly{F}, x::F) where {F}
    q = Q(x)
    return iszero(q) ? zero(F) : P(x) * inv(q)
end

"""
    canonical(P, Q) -> (P, Q)

The reduced form of P/Q: divided by gcd(P, Q), then by the leading coefficient of Q (Q ≠ 0).
"""
function canonical(P::FieldPoly{F}, Q::FieldPoly{F}) where {F}
    iszero(Q) && throw(ArgumentError("zero denominator"))
    g = gcd(P, Q)
    P, Q = div(P, g), div(Q, g)
    l = inv(leading_coefficient(Q))
    return l * P, l * Q
end

strictly_consistent(P::FieldPoly{F}, Q::FieldPoly{F}, xs::AbstractVector{F}, ys::AbstractVector{F}) where {F} =
    all(i -> ys[i] * Q(xs[i]) == P(xs[i]), eachindex(xs, ys))

consistent(P::FieldPoly{F}, Q::FieldPoly{F}, xs::AbstractVector{F}, ys::AbstractVector{F}) where {F} =
    all(i -> (q = Q(xs[i]); iszero(q) || ys[i] * q == P(xs[i])), eachindex(xs, ys))

"""
    orbit_mass(xs, d)

The size of the union of the orbits of the entries of `xs` under x ↦ x^(2^d) (duplicates and
conjugates counted once). A polynomial with coefficients in GF(2^d) that vanishes on `xs`
vanishes on this union, so it is zero if its degree is below `orbit_mass(xs, d)`.
"""
function orbit_mass(xs::AbstractVector{F}, d::Int) where {F}
    seen = Set{F}()
    for x in xs
        x in seen && continue
        y = x
        while true
            push!(seen, y)
            y = frobenius(y, d)
            y == x && break
        end
    end
    return length(seen)
end

"""
    cleared_solve(xs, ys, d, R1, R2) -> (P, Q) or nothing

A nonzero solution of y_i Q(x_i) = P(x_i) (all i) with P, Q ∈ GF(2^d)[X], deg P ≤ R1,
deg Q ≤ R2, not reduced. The scaling is fixed by q_J = 1, q_j = 0 for j > J, for the first
consistent J = R2, …, 0; the unknown bits are those of p_0 … p_R1, q_0 … q_{J-1} over the rank
basis of GF(2^d); free variables are zero. `nothing` if no J is consistent (Q = 0 is excluded).
"""
function cleared_solve(xs::AbstractVector{F}, ys::AbstractVector{F}, d::Int, R1::Int, R2::Int) where {F}
    n = degree(F)
    m = length(xs)
    e = subfield_basis(F, d)
    D = max(R1, R2)
    pw = [x^j for x in xs, j in 0:D]                      # pw[i, j + 1] = x_i^j
    for J in R2:-1:0
        N = d * (R1 + 1 + J)
        Phi = Matrix{Bool}(undef, m * n, N)
        Y = Matrix{Bool}(undef, m * n, 1)
        for i in 1:m
            rhs = bits(ys[i] * pw[i, J + 1])             # q_J = 1 moved to the right
            for b in 1:n
                Y[(i - 1) * n + b, 1] = isodd(rhs >> (b - 1))
            end
            for j in 0:R1, t in 1:d                       # p_j
                v = bits(e[t] * pw[i, j + 1])
                col = j * d + t
                for b in 1:n
                    Phi[(i - 1) * n + b, col] = isodd(v >> (b - 1))
                end
            end
            for j in 0:(J - 1), t in 1:d                  # q_j, j < J
                v = bits(e[t] * ys[i] * pw[i, j + 1])
                col = (R1 + 1 + j) * d + t
                for b in 1:n
                    Phi[(i - 1) * n + b, col] = isodd(v >> (b - 1))
                end
            end
        end
        Θ, _ = bit_solve(Phi, Y)
        coef(k) = sum((e[t] for t in 1:d if Θ[k * d + t, 1]); init = zero(F))
        P = FieldPoly(F[coef(j) for j in 0:R1])
        Q = FieldPoly(F[[coef(R1 + 1 + j) for j in 0:(J - 1)]; one(F)])
        strictly_consistent(P, Q, xs, ys) && return P, Q
    end
    return nothing
end

"Samples needed for a strict certificate when every sample has a full orbit (n/d points): ⌊d(r1 + r2)/n⌋ + 1."
ransac_size(n::Int, d::Int, r1::Int, r2::Int) = fld(d * (r1 + r2), n) + 1

within(P, Q, r1, r2) = degree(P) <= r1 && degree(Q) <= r2

"""
    rational_solve(xs, ys, d, r1, r2; poles = :clear, rng, trials = 100)
        -> (; P, Q, certified) or nothing

A reduced hypothesis P/Q of the class (d, r1, r2) consistent with the data, or `nothing`.

- `poles = :none`: the strict system (degrees r1, r2); a pole alone may admit a spurious constant.
  `certified`: `orbit_mass(xs, d) > r1 + r2`.
- `poles = :clear`: the system for (P Q, Q²) (degrees r1 + r2, 2 r2), which holds at the poles
  as well, then reduced; `nothing` unless the result lies in the class and is consistent.
- `poles = :ransac`: strict solutions on random subsets of `ransac_size` samples, the one with
  most strict agreements refitted on its agreeing samples; then as for `:clear`.

For `:clear` and `:ransac`, `certified` is `orbit_mass(xs[Q(x) ≠ 0], d) > r1 + 2 r2`.
"""
function rational_solve(xs::AbstractVector{F}, ys::AbstractVector{F}, d::Int, r1::Int, r2::Int;
                        poles::Symbol = :clear, rng::AbstractRNG = Random.default_rng(),
                        trials::Int = 100) where {F}
    n = degree(F)
    if poles === :none
        s = cleared_solve(xs, ys, d, r1, r2)
        s === nothing && return nothing
        P, Q = canonical(s...)
        return (; P, Q, certified = orbit_mass(xs, d) > r1 + r2)
    elseif poles === :clear
        s = cleared_solve(xs, ys, d, r1 + r2, 2 * r2)
        s === nothing && return nothing
        P, Q = canonical(s...)
    elseif poles === :ransac
        m = length(xs)
        k = min(m, ransac_size(n, d, r1, r2))
        best, best_agree = nothing, -1
        for _ in 1:trials
            idx = randperm(rng, m)[1:k]
            s = cleared_solve(xs[idx], ys[idx], d, r1, r2)
            s === nothing && continue
            Pc, Qc = canonical(s...)
            within(Pc, Qc, r1, r2) || continue
            agree = count(i -> ys[i] * Qc(xs[i]) == Pc(xs[i]), 1:m)
            if agree > best_agree
                best, best_agree = (Pc, Qc), agree
            end
            best_agree == m && break
        end
        best === nothing && return nothing
        Pb, Qb = best
        in = [i for i in 1:m if ys[i] * Qb(xs[i]) == Pb(xs[i])]
        s = cleared_solve(xs[in], ys[in], d, r1, r2)
        s === nothing && return nothing
        P, Q = canonical(s...)
    else
        throw(ArgumentError("poles must be :none, :clear or :ransac"))
    end
    (within(P, Q, r1, r2) && consistent(P, Q, xs, ys)) || return nothing
    regular = [x for x in xs if !iszero(Q(x))]
    return (; P, Q, certified = orbit_mass(regular, d) > r1 + 2 * r2)
end

"""
    rational_srm_solve(xs, ys, r1, r2; certified = true, kw...) -> (d, P, Q)

The classes (d, r1, r2), d | n ascending (|class| grows with d): the first d for which
`rational_solve` returns a hypothesis (with `certified`: a certified one). `(0, nothing, nothing)`
if none. Keywords go to `rational_solve`.
"""
function rational_srm_solve(xs::AbstractVector{F}, ys::AbstractVector{F}, r1::Int, r2::Int;
                            certified::Bool = true, kw...) where {F}
    for d in divisors_of(degree(F))
        h = rational_solve(xs, ys, d, r1, r2; kw...)
        h === nothing && continue
        certified && !h.certified && continue
        return d, h.P, h.Q
    end
    return 0, nothing, nothing
end

# ------------------------------------------------------------------ targets

"A uniform element of GF(2^d) ⊂ F, through the rank basis."
rand_sub(rng::AbstractRNG, e::Vector{F}) where {F} =
    sum((e[t] for t in eachindex(e) if rand(rng, Bool)); init = zero(F))

"""
    random_rational(rng, F, d, r1, r2) -> (P, Q)

A reduced P/Q over GF(2^d) ⊂ F with deg P = r1 and Q monic of degree r2, coefficients uniform
(rejection until gcd(P, Q) = 1).
"""
function random_rational(rng::AbstractRNG, ::Type{F}, d::Int, r1::Int, r2::Int) where {F}
    e = subfield_basis(F, d)
    while true
        p = [rand_sub(rng, e) for _ in 0:r1]
        q = [[rand_sub(rng, e) for _ in 1:r2]; one(F)]
        iszero(p[end]) && continue
        P, Q = FieldPoly(p), FieldPoly(q)
        isone(gcd(P, Q)) && return P, Q
    end
end

"""
    mobius(c1, b1, c2, b2) -> (f, P, Q)

The Möbius map f(x) = c2 (c1 x + b1)^(-1) + b2 (σ(0) = 0, so f = b2 at the pole) and its reduced
form P/Q = (b2 x + (b2 b1 + c2)/c1) / (x + b1/c1); needs c1, c2 ≠ 0.
"""
function mobius(c1::F, b1::F, c2::F, b2::F) where {F}
    (iszero(c1) || iszero(c2)) && throw(ArgumentError("c1, c2 must be nonzero"))
    f(x) = (u = c1 * x + b1; c2 * (iszero(u) ? u : inv(u)) + b2)
    i = inv(c1)
    return f, FieldPoly(F[(b2 * b1 + c2) * i, b2]), FieldPoly(F[b1 * i, one(F)])
end

end
