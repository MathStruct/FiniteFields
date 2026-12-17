# R10. A reduced monic linear denominator leaves b₂ as the coefficient of x in P.
function predict_fraction(kind, P, Q, x)
    if kind === :mobius && iszero(Q(x))
        return length(P.coeffs) == 2 ? P.coeffs[2] : zero(x)
    end
    # For u/(c + b*u), u = 0 maps to inv_act(b). The leading ratio is 1/b.
    if kind === :inner && degree(P) == degree(Q) == 1 && iszero(P(x))
        return leading_coefficient(P) / leading_coefficient(Q)
    end
    return rational_eval(P,Q,x)
end

function network(kind, a, x)
    if kind === :generic
        return inv_act(a[2](inv_act(a[1](x))))
    elseif kind === :quadratic
        return ((a[3]*x + a[2])*x + a[1]) * inv_act((x + a[5])*x + a[4])
    end
    y = a[3]*inv_act(a[1]*x + a[2]) + a[4]
    return kind === :structured ? inv_act(y) : y
end

function parameters(rng, F, d, kind)
    if kind === :generic
        return ntuple(_ -> random_bitaffine(rng, storage_type(F), degree(F)), 2)
    elseif kind === :quadratic
        P,Q = random_rational(rng,F,d,2,2)
        return (P.coeffs..., Q.coeffs[1:2]...)
    end
    a = random_over(rng,F,d,4)
    while iszero(a[1]) || iszero(a[3])
        a = random_over(rng,F,d,4)
    end
    return Tuple(a)
end

function perturb(rng, a, rate)
    map(a) do x
        x isa BitAffine && return EvolutionSearch.mutate(rng,x,rate)
        v = bits(x)
        for i in 0:degree(typeof(x))-1
            rand(rng) < rate && (v ⊻= one(v) << i)
        end
        unsafe_frombits(typeof(x),v)
    end
end

function local_model(rng,kind,xs,ys,init,budget)
    n = degree(eltype(xs))
    size = kind === :generic ? 2*n*(n+1) : n*length(init)
    loss(a) = sum(i -> count_ones(bits(network(kind,a,xs[i]) + ys[i])), eachindex(xs))
    result = es_search(rng,loss,init; solved=a -> loss(a)==0, offspring=perturb,
                       rate=1/size, max_evals=budget)
    return x -> network(kind,result.best,x)
end

function learn(method,kind,d,xs,ys,rng,budget)
    n = degree(eltype(xs))
    r = kind === :mobius ? 1 : 2
    if method === :es
        init = parameters(rng,eltype(xs),n,kind)
        return local_model(rng,kind,xs,ys,init,budget), 0
    elseif method === :poly
        V = [x^j for x in xs, j in 0:r]
        h,c = SubfieldLattice.srm(V,ys,SubfieldLattice.divisors_of(n); unique=true)
        isnothing(c) && return nothing, 0
        return FieldPoly(c), h
    elseif method === :fixed
        a = rational_solve(xs,ys,d,r,r)
        isnothing(a) && return nothing, 0
        return (x -> predict_fraction(kind,a.P,a.Q,x)), d
    end
    h,P,Q = rational_srm_solve(xs,ys,r,r)
    h == 0 && return nothing, 0
    rule = method === :corrected ? :inner : kind
    return (x -> predict_fraction(rule,P,Q,x)), h
end

matches(f,xs,ys) = !isnothing(f) && all(i -> f(xs[i]) == ys[i], eachindex(xs))
function trial(F,d,kind,seed,domain,grid; budget=1024)
    n = degree(F)
    key = 100000*n + 1000*d + seed
    rng = Xoshiro(key)
    inputs = domain[randperm(rng,length(domain))[1:maximum(grid)]]
    a = parameters(rng,F,d,kind)
    truth = network.(kind,Ref(a),domain)
    # For a nonzero outer shift the inner zero is exceptional for the reduced fraction.
    exceptional = kind === :structured && !iszero(a[4]) ? a[2]/a[1] : nothing
    rows = NamedTuple[]
    for m in grid
        xs = inputs[1:m]
        ys = network.(kind,Ref(a),xs)
        methods = (:poly,:fixed,:lattice,:es)
        for method in (kind === :structured ? (methods..., :corrected) : methods)
            search_rng = Xoshiro(key + 10000000)
            seconds = @elapsed f,h = learn(method,kind,d,xs,ys,search_rng,budget)
            fit = matches(f,xs,ys)
            exact = fit && matches(f,domain,truth)
            sampled_inner_zero = exceptional in xs
            push!(rows,(;n,d,kind,seed,m,method,h,fit,exact,sampled_inner_zero,seconds))
        end
    end
    return rows
end
