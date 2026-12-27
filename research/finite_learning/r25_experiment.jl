include("r24_experiment.jl")

# Each child with the smaller minimum leaf goes first at every fork.
function layouts25(xs)
    length(xs)==1 && return [Tuple(xs)]
    out = Tuple[]
    for mask in 1:2:(1<<length(xs))-1
        count_ones(mask)==length(xs)÷2 || continue
        left = xs[digits(mask,base=2,pad=length(xs)).==1]
        for l in layouts25(left), r in layouts25(setdiff(xs,left))
            push!(out,(l...,r...))
        end
    end
    out
end
const trees25 = NTuple{8,Int}[layouts25(collect(1:8))...]
products25(x,t) = ntuple(i->x[t[2i-1]]*x[t[2i]],4)

function learn25(rows)
    fits = Tuple{NTuple{8,Int},NTuple{7,GF16}}[]
    unknown = 0
    for t in trees25
        rank,p,ok = lifted_status24([(products25(x,t),y) for (x,y) in rows])
        unknown += ok && rank<15
        isnothing(p) || push!(fits,(t,p))
    end
    fits,unknown
end

function signature25((t,p))
    map(0:255) do k
        x = ntuple(i->isodd(k>>(i-1)) ? one(GF16) : zero(GF16),8)
        tree24(products25(x,t),p)
    end
end
