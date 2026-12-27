struct ASRelation{F}
    b::F
    c::F
    function ASRelation(b::F,c::F) where F
        iszero(b) && throw(ArgumentError("zero slope"))
        new{F}(b,c)
    end
end

residual(R,x,y) = y*y+y+R.b*x+R.c
forward_roots(R::ASRelation{F},x::F) where F =
    [y for y in elements(F) if iszero(residual(R,x,y))]
inverse_image(R,y) = (y*y+y+R.c)/R.b
true_degree(R) = lcm(minimal_degree(R.b),minimal_degree(R.c))
oracle(R,X) = Dict(x => forward_roots(R,x) for x in X)

function target(rng,F,d)
    while true
        b,c = random_over(rng,F,d,2)
        iszero(b) || return ASRelation(b,c)
    end
end

training_system(xs,ys) = (hcat(xs,ones(eltype(xs),length(xs))), ys .* ys .+ ys)

function learn_relation(xs,ys,F,method=:relation_srm)
    method in (:relation_fixed,:relation_srm,:relation_srm_loose) || throw(ArgumentError("unknown learner"))
    V,z = training_system(xs,ys)
    if method == :relation_fixed
        length(unique(xs)) < 2 && return nothing,0
        d,a = degree(F),fixed_solve(V,z)
    else
        d,a = srm(V,z,divisors_of(degree(F)); unique=method == :relation_srm)
    end
    # Both SRM variants use the first selected class. Reject a zero slope without retrying.
    (a === nothing || iszero(a[1])) && return nothing,d
    return ASRelation(a...),d
end

function generate(rng,R::ASRelation{F},X,budget) where F
    counts = Dict{Tuple{F,F},Int}()
    cache = Dict{F,Vector{F}}()
    for _ in 1:budget
        x = rand(rng,X)
        while !iszero(field_trace(R.b*x+R.c))
            x = rand(rng,X)
        end
        accepted = x
        roots = get!(cache,accepted) do
            forward_roots(R,accepted)
        end
        p = (x,rand(rng,roots))
        counts[p] = get(counts,p,0)+1
    end
    counts
end
