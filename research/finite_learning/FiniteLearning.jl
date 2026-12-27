# The R4 learners ("Learning as decoding", vault/Research/), on FiniteFieldArithmetic.jl's fields:
#   field_solve / field_ransac  Gaussian elimination over any field F (generic: column updates
#                               through the package's constant-times-array broadcasts)
#   bit_solve / bit_ransac      the same over GF(2) on bit-packed rows (a specialisation of
#                               field_solve for GF2, cross-checked against it in test_r4.jl)
#   rda_fit                     reverse derivative ascent (Wilson-Zanasi, Definitions 23-24) for a
#                               model linear in its parameters
#   mlp_fit                     a small ReLU network, Adam, binary cross-entropy
module FiniteLearning

using FiniteFieldArithmetic, Random
using FiniteFieldArithmetic: bits

export monomials, features, field_solve, field_ransac, accuracy,
       to_bits, from_bits, bit_monomials, bit_features, bit_solve, bit_predict, bit_ransac,
       rda_step, rda_step!, rda_fit, mlp_fit

# ------------------------------------------------------------------------- targets and features

"Exponent vectors α ∈ ℕ^k with |α| ≤ r, by degree (all reduced: r < q)."
function monomials(k::Int, r::Int)
    out = Vector{Int}[]
    for d in 0:r, a in Iterators.product(ntuple(_ -> 0:d, k)...)
        sum(a) == d && push!(out, collect(a))
    end
    return out
end

"The evaluation matrix V[i, j] = X[i, :]^mons[j]."
function features(X::AbstractMatrix{F}, mons::Vector{Vector{Int}}) where {F}
    m = size(X, 1)
    V = fill(one(F), m, length(mons))
    for (j, α) in enumerate(mons), (l, e) in enumerate(α), _ in 1:e
        @views V[:, j] .*= X[:, l]
    end
    return V
end

accuracy(pred::AbstractVector, truth::AbstractVector) = count(pred .== truth) / length(truth)

# ------------------------------------------------------------------------- over a field

"""
    field_solve(V, y) -> (c, rank)

Solve `V c = y` over the field of the entries by Gaussian elimination; free variables are zero.
`c === nothing` if the system is inconsistent. Columns are updated with `a .* f` broadcasts.
"""
function field_solve(V::AbstractMatrix{F}, y::AbstractVector{F}) where {F}
    m, N = size(V)
    A = hcat(V, y)
    used = falses(m)
    piv = Tuple{Int, Int}[]                   # (column, row)
    f = Vector{F}(undef, m)
    for j in 1:N
        p = 0
        for i in 1:m
            if !used[i] && !iszero(A[i, j])
                p = i; break
            end
        end
        p == 0 && continue
        ip = inv(A[p, j])
        for l in 1:N+1
            A[p, l] *= ip
        end
        f .= @view A[:, j]
        f[p] = zero(F)
        for l in 1:N+1
            a = A[p, l]
            iszero(a) && continue
            @views A[:, l] .+= a .* f
        end
        used[p] = true
        push!(piv, (j, p))
    end
    for i in 1:m
        !used[i] && !iszero(A[i, N+1]) && return nothing, length(piv)
    end
    c = fill(zero(F), N)
    for (j, p) in piv
        c[j] = A[p, N+1]
    end
    return c, length(piv)
end

"Best-agreement solution over random minimal subsets (RANSAC). Returns (c, agreement)."
function field_ransac(V::AbstractMatrix{F}, y::AbstractVector{F}, rng::AbstractRNG;
                      trials::Int = 2000, budget::Float64 = Inf) where {F}
    m, N = size(V)
    best, best_agree, t0 = fill(zero(F), N), -1, time()
    for _ in 1:trials
        idx = randperm(rng, m)[1:min(N, m)]
        c, r = field_solve(V[idx, :], y[idx])
        (c === nothing || r < N) && continue
        agree = count(V * c .== y)
        if agree > best_agree
            best, best_agree = c, agree
        end
        (best_agree == m || time() - t0 > budget) && break
    end
    return best, best_agree
end

# ------------------------------------------------------------------------- over GF(2), on bits

"Bit matrix of X (m × k field elements): column (l - 1) n + i is bit i - 1 of X[:, l]."
function to_bits(X::AbstractMatrix{F}) where {F}
    n = degree(F)
    m, k = size(X)
    B = Matrix{Bool}(undef, m, k * n)
    for l in 1:k, i in 1:n, s in 1:m
        B[s, (l - 1) * n + i] = isodd(bits(X[s, l]) >> (i - 1))
    end
    return B
end

function from_bits(B::AbstractMatrix{Bool}, ::Type{F}) where {F}
    n = degree(F)
    m, kn = size(B)
    S = typeof(bits(zero(F)))
    X = Matrix{F}(undef, m, kn ÷ n)
    for s in 1:m, l in 1:kn÷n
        v = zero(S)
        for i in 1:n
            B[s, (l - 1) * n + i] && (v |= one(S) << (i - 1))
        end
        X[s, l] = F(v)
    end
    return X
end

"Subsets of 1:N of size ≤ R (the F2-monomials of degree ≤ R), by degree."
function bit_monomials(N::Int, R::Int)
    out = [Int[]]
    for d in 1:R
        level = Vector{Int}[]
        for s in out
            length(s) == d - 1 || continue
            for i in (isempty(s) ? 1 : last(s) + 1):N
                push!(level, [s; i])
            end
        end
        append!(out, level)
    end
    return out
end

function bit_features(B::AbstractMatrix{Bool}, mons::Vector{Vector{Int}})
    Phi = trues(size(B, 1), length(mons))
    Phi = Matrix{Bool}(Phi)
    for (j, s) in enumerate(mons), i in s
        @views Phi[:, j] .&= B[:, i]
    end
    return Phi
end

"""
    bit_solve(Phi, Y) -> (Θ, rank)

`Phi Θ = Y` over GF(2) for all columns of `Y` at once, rows packed into `UInt64` words.
Free variables are zero; on inconsistent data the pivot rows are used anyway.
"""
function bit_solve(Phi::AbstractMatrix{Bool}, Y::AbstractMatrix{Bool})
    m, N = size(Phi)
    n = size(Y, 2)
    W = cld(N + n, 64)
    A = zeros(UInt64, W, m)                    # column s = equation s
    for s in 1:m, j in 1:N+n
        bit = j <= N ? Phi[s, j] : Y[s, j - N]
        bit && (A[(j - 1) >> 6 + 1, s] |= UInt64(1) << ((j - 1) & 63))
    end
    used = falses(m)
    piv = Tuple{Int, Int}[]
    for j in 1:N
        w, b = (j - 1) >> 6 + 1, (j - 1) & 63
        p = 0
        for s in 1:m
            if !used[s] && isodd(A[w, s] >> b)
                p = s; break
            end
        end
        p == 0 && continue
        for s in 1:m
            if s != p && isodd(A[w, s] >> b)
                for v in 1:W
                    A[v, s] ⊻= A[v, p]
                end
            end
        end
        used[p] = true
        push!(piv, (j, p))
    end
    Θ = falses(N, n)
    Θ = Matrix{Bool}(Θ)
    for (j, p) in piv, o in 1:n
        jj = N + o
        Θ[j, o] = isodd(A[(jj - 1) >> 6 + 1, p] >> ((jj - 1) & 63))
    end
    return Θ, length(piv)
end

gf2_mul(Phi::AbstractMatrix{Bool}, Θ::AbstractMatrix{Bool}) = isodd.(Phi * Θ)

"Predicted field elements (one output) from bit features and parameters."
bit_predict(Phi::AbstractMatrix{Bool}, Θ::AbstractMatrix{Bool}, ::Type{F}) where {F} =
    vec(from_bits(gf2_mul(Phi, Θ), F))

function bit_ransac(Phi::AbstractMatrix{Bool}, Y::AbstractMatrix{Bool}, rng::AbstractRNG;
                    trials::Int = 2000, budget::Float64 = Inf)
    m, N = size(Phi)
    best, best_agree, t0 = Matrix{Bool}(falses(N, size(Y, 2))), -1, time()
    for _ in 1:trials
        idx = randperm(rng, m)[1:min(N, m)]
        Θ, r = bit_solve(Phi[idx, :], Y[idx, :])
        r < N && continue
        agree = count(all(gf2_mul(Phi, Θ) .== Y; dims = 2))
        if agree > best_agree
            best, best_agree = Θ, agree
        end
        (best_agree == m || time() - t0 > budget) && break
    end
    return best, best_agree
end

# ------------------------------------------------------------------------- RDA

"""
    rda_step!(θ, φ, y, δ)

One step of reverse derivative ascent for f(θ, x) = φ(x)ᵀ θ over GF(2): model error
δ = f(θ, x) + y, reverse derivative in the parameters φ(x) ⊗ δ, θ' = θ + φ(x) ⊗ δ
(Wilson-Zanasi, Definition 23).
"""
function rda_step!(θ::AbstractMatrix{Bool}, φ::AbstractVector{Bool}, y::AbstractVector{Bool},
                   δ::AbstractVector{Bool})
    N, n = size(θ)
    for o in 1:n
        acc = y[o]
        for i in 1:N
            acc ⊻= φ[i] & θ[i, o]
        end
        δ[o] = acc
    end
    for o in 1:n
        δ[o] || continue
        for i in 1:N
            θ[i, o] ⊻= φ[i]
        end
    end
    return θ
end

rda_step(θ::AbstractMatrix{Bool}, φ::AbstractVector{Bool}, y::AbstractVector{Bool}) =
    rda_step!(Matrix{Bool}(θ), φ, y, Vector{Bool}(undef, size(θ, 2)))

"rda (Definition 24) over shuffled epochs; returns the parameters with the best training accuracy."
function rda_fit(Phi::AbstractMatrix{Bool}, Y::AbstractMatrix{Bool}, rng::AbstractRNG;
                 epochs::Int = 20, init = nothing, budget::Float64 = Inf)
    m, N = size(Phi)
    n = size(Y, 2)
    θ = init === nothing ? Matrix{Bool}(falses(N, n)) : Matrix{Bool}(init)
    trainacc(t) = count(all(gf2_mul(Phi, t) .== Y; dims = 2)) / m
    best, best_acc, t0 = copy(θ), trainacc(θ), time()
    δ = Vector{Bool}(undef, n)
    PhiT, YT = permutedims(Phi), permutedims(Y)          # rows as contiguous columns
    for _ in 1:epochs
        for s in randperm(rng, m)
            @views rda_step!(θ, PhiT[:, s], YT[:, s], δ)
        end
        a = trainacc(θ)
        if a > best_acc
            best, best_acc = copy(θ), a
        end
        (best_acc == 1.0 || time() - t0 > budget) && break
    end
    return best
end

# ------------------------------------------------------------------------- MLP

"""
    mlp_fit(X, Y, rng; hidden, epochs, layers = 2, lr = 1f-3, batch = 64, budget = Inf)

ReLU network on ±1 inputs, sigmoid outputs, binary cross-entropy, Adam; stops at 100 % training
accuracy. Returns a predictor `Matrix{Bool} -> Matrix{Bool}`.
"""
function mlp_fit(X::AbstractMatrix{Bool}, Y::AbstractMatrix{Bool}, rng::AbstractRNG;
                 hidden::Int, epochs::Int, layers::Int = 2, lr::Float32 = 1f-3,
                 batch::Int = 64, budget::Float64 = Inf)
    model, step!, perfect = mlp_state(X,Y,rng,hidden,layers,lr,batch)
    t0 = time()
    for _ in 1:epochs
        step!()
        (perfect() || time() - t0 > budget) && break
    end
    return model
end

# Expose an epoch boundary so R17 can charge updates and checkpoint the best fit.
function mlp_state(X,Y,rng,hidden,layers,lr,batch)
    Xf = Float32.(2 .* permutedims(X) .- 1)              # features × samples
    Yf = Float32.(permutedims(Y))
    sizes = [size(Xf, 1); fill(hidden, layers); size(Yf, 1)]
    Ws = [randn(rng, Float32, b, a) .* sqrt(2f0 / a) for (a, b) in zip(sizes[1:end-1], sizes[2:end])]
    bs = [zeros(Float32, b) for b in sizes[2:end]]
    ps = [Ws; bs]
    ms = [zero(p) for p in ps]; vs = [zero(p) for p in ps]
    L = length(Ws)
    function forward(Xin)
        hs = Matrix{Float32}[Xin]
        for l in 1:L-1
            push!(hs, max.(Ws[l] * hs[end] .+ bs[l], 0f0))
        end
        return hs, Ws[L] * hs[end] .+ bs[L]
    end
    m = size(Xf,2)
    counter = Ref(0)
    function step!()
        perm = randperm(rng, m)
        for s in 1:batch:m
            idx = perm[s:min(s + batch - 1, m)]
            hs, z = forward(Xf[:, idx])
            g = (1f0 ./ (1f0 .+ exp.(-z)) .- Yf[:, idx]) ./ length(idx)
            gW = Vector{Matrix{Float32}}(undef, L); gb = Vector{Vector{Float32}}(undef, L)
            for l in L:-1:1
                gW[l] = g * hs[l]'; gb[l] = vec(sum(g; dims = 2))
                l > 1 && (g = (Ws[l]' * g) .* (hs[l] .> 0))
            end
            t = (counter[] += 1)
            for (i, (p, gp)) in enumerate(zip(ps, [gW; gb]))
                @. ms[i] = 0.9f0 * ms[i] + 0.1f0 * gp
                @. vs[i] = 0.999f0 * vs[i] + 0.001f0 * gp * gp
                @. p -= lr * (ms[i] / (1 - 0.9f0^t)) / (sqrt(vs[i] / (1 - 0.999f0^t)) + 1f-8)
            end
        end
    end
    model = Xin -> permutedims(forward(Float32.(2 .* permutedims(Xin) .- 1))[2] .> 0)
    perfect = () -> all((forward(Xf)[2] .> 0) .== (Yf .> 0.5f0))
    return model, step!, perfect
end

end # module
