using Test
include("r33_experiment.jl")

@testset "Nonzero product trees" begin
    @test_throws ArgumentError learn33(identity,1,Xoshiro(1))
    function check(a,seed)
        calls = Ref(0)
        f = x->(calls[]+=1; eval26(a,x))
        r = learn33(f,length(a.edges)+1,Xoshiro(seed))
        @test r.calls == calls[]
        @test canonical26(a,true)==canonical26(r.tree,true)
        @test canonical26(a)==canonical26(r.tree)
        r.retargets
    end
    for u in E24[2:end]
        check(Tree29([(1,2)],[u]),1)
        for v in E24[2:end], k in 1:3
            i,j = setdiff(1:3,k)
            check(Tree29([(i,j),(4,k)],[u,v]),k)
        end
    end
    # Three balanced splits and twelve choices of the bottom pair and next leaf.
    layouts = Vector{Tuple{Int,Int}}[]
    for i in 1:4, j in i+1:4
        a,b = setdiff(1:4,[i,j])
        i==1 && push!(layouts,[(i,j),(a,b),(5,6)])
        push!(layouts,[(i,j),(5,a),(6,b)],[(i,j),(5,b),(6,a)])
    end
    N=0
    for edges in layouts, u in E24[2:end], v in E24[2:end], w in E24[2:end]
        a = Tree29(edges,[u,v,w])
        N+=1
        check(a,N)
    end
    @test N==50625
    for shape in (:comb,:random), n in (4,8,32,64)
        @test sum(check(teacher29(Xoshiro(s),n,shape;nonzero=true),10000+s)
                  for s in 1:20)>0
    end
end

@testset "Retarget a hidden product boundary" begin
    # Freezing x4=1 cancels the two inner offsets. S={2,3} must
    # be grouped before leaf 1 despite all three pair labels agreeing.
    a = Tree29([(2,3),(5,4),(1,6)],ones(GF16,3))
    x = ones(GF16,4)
    f = x->eval26(a,x)
    A = 1:3
    recover33(f,x,A,record33(f,x,A),[2,3])
    @test x[4]==one(GF16)
    @test x[2]*x[3]!=one(GF16)
    @test all(!iszero,record33(f,x,A)[2:end])
end

@testset "Singleton and root targets" begin
    for n in 1:3, S in unique([[1],collect(1:n)])
        x = ones(GF16,n)
        A = 1:n
        f = prod
        recover33(f,x,A,record33(f,x,A),S)
        @test prod(x[S])!=one(GF16)
        @test all(!iszero,record33(f,x,A)[2:end])
    end
end
